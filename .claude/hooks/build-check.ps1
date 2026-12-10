# PostToolUse hook (Edit|Write): after a C++ source edit, rebuild the agent build and report compiler
# errors back to Claude (exit 2 + stderr). Quiet when the build is fine or the file isn't C++.
$ErrorActionPreference = 'SilentlyContinue'
$raw = [Console]::In.ReadToEnd()
try { $evt = $raw | ConvertFrom-Json } catch { exit 0 }
$file = $evt.tool_input.file_path
if (-not $file -or $file -notmatch '\.(cpp|cc|c|h|hpp)$') { exit 0 }

# Build the checkout that holds the edited file (#1197), not the session's start folder: walk up from the file to the
# first folder with both CMakeLists.txt and a .git entry (a worktree's .git is a file). No such folder: skip.
$repo = $null
$dir = Split-Path -Parent ([IO.Path]::GetFullPath($file))
while ($dir) {
    if ((Test-Path (Join-Path $dir 'CMakeLists.txt')) -and (Test-Path (Join-Path $dir '.git'))) { $repo = $dir; break }
    $parent = Split-Path -Parent $dir
    if ($parent -eq $dir) { break }
    $dir = $parent
}
if (-not $repo) { exit 0 }
$build = Join-Path $repo 'build/check'
if (-not (Test-Path (Join-Path $build 'CMakeCache.txt'))) { exit 0 } # not configured here: skip (the capture skill configures it)

# Someone else's quiet window (#1477, tools/slot.sh): don't build now; the next edit (or a manual build) catches up.
$slot = Join-Path $repo 'tools/slot.sh'
$bash = 'C:\Program Files\Git\bin\bash.exe'
if ((Test-Path $slot) -and (Test-Path $bash)) {
    Push-Location $repo
    $q = (& $bash $slot quiet-other 2>$null) -join ''
    $quiet = ($LASTEXITCODE -eq 0)
    Pop-Location
    if ($quiet) { exit 0 }
}

# Below-normal priority (#1197): cmake and the compilers inherit it, so a build never stutters a running game.
try { (Get-Process -Id $PID).PriorityClass = 'BelowNormal' } catch {}
$env:PATH = "C:\Program Files\CMake\bin;C:\raylib\w64devkit\bin;$env:PATH"
# (#2669) One hook build per checkout at a time: two edits in a row used to start two builds with interleaved output. A named
# mutex per checkout; a later hook waits up to 90 s for the first, then leaves it to that build (it compiles the same tree).
$key = [BitConverter]::ToString((New-Object Security.Cryptography.MD5CryptoServiceProvider).ComputeHash([Text.Encoding]::UTF8.GetBytes($repo.ToLowerInvariant()))) -replace '-', ''
$mutexName = "Global\raylibgame-build-check-$key"
$mutex = New-Object System.Threading.Mutex($false, $mutexName)
$have = $false
try { $have = $mutex.WaitOne(90000) } catch [System.Threading.AbandonedMutexException] { $have = $true }
if (-not $have) { exit 0 }
try {
    # (#2669) The build runs with its own deadline (200 s of the hook's 240): a build still going at that point is reported as
    # "still running", never as a failure; before, the hook was killed mid-build and the harness showed the half-finished
    # "Building CXX object" lines as "build/check failed".
    $logf = Join-Path $env:TEMP ('build-check-' + $PID + '.log')
    $p = Start-Process -FilePath cmake -ArgumentList @('--build', "`"$build`"", '-j', '4') -NoNewWindow -PassThru -RedirectStandardOutput $logf -RedirectStandardError ($logf + '.err')
    $null = $p.Handle # keeps the process handle open: without it ExitCode reads empty after WaitForExit (a PowerShell quirk)
    $done = $p.WaitForExit(200000)
    if (-not $done) {
        # Stopped, not left running: a child that outlives the hook keeps the harness's output pipe open, so the hook would
        # still hit its 240 s timeout and show half a build as a failure. The next edit or a manual build continues from the
        # objects already built.
        & taskkill /T /F /PID $p.Id 2>&1 | Out-Null
        Remove-Item $logf, ($logf + '.err') -ErrorAction SilentlyContinue
        [Console]::Out.WriteLine("build-check: the build after editing $([IO.Path]::GetFileName($file)) was stopped at 200 s; this is not a failure. Run it through tools/quiet.sh to see the result (it continues from the objects built so far).")
        exit 0
    }
    $p.WaitForExit()
    $rc = $p.ExitCode
    $out = @(Get-Content $logf) + @(Get-Content ($logf + '.err'))
    Remove-Item $logf, ($logf + '.err') -ErrorAction SilentlyContinue
} finally { if ($have) { try { $mutex.ReleaseMutex() } catch {} } }
if ($rc -eq 0) {
    # Warnings in the file just edited (a missed -Wformat once crashed a test, #1378): report them, capped.
    $leaf = [IO.Path]::GetFileName($file)
    $warns = $out | Where-Object { $_ -match 'warning:' -and $_ -match [regex]::Escape($leaf) } | Select-Object -First 10
    if ($warns) {
        [Console]::Error.WriteLine("build-check: build ok, but warnings in ${leaf}:")
        $warns | ForEach-Object { [Console]::Error.WriteLine($_) }
        exit 2
    }
    exit 0
}

# Errors only (warnings are noise here), capped so the context stays small.
$errs = $out | Where-Object { $_ -match 'error:|undefined reference|Error [0-9]' } | Select-Object -First 25
if (-not $errs) {
    # (#2669) A non-zero exit with no compiler error is not an edit problem (a killed build, a full disk, a linker target in
    # use): say what happened, with the last lines, and do not block the edit.
    [Console]::Out.WriteLine("build-check: cmake exited $rc after editing $([IO.Path]::GetFileName($file)) with no compiler error in its output (killed or disk full?); last lines:")
    $out | Select-Object -Last 8 | ForEach-Object { [Console]::Out.WriteLine($_) }
    exit 0
}
[Console]::Error.WriteLine("build-check: build/check failed after editing $([IO.Path]::GetFileName($file)):")
$errs | ForEach-Object { [Console]::Error.WriteLine($_) }
exit 2
