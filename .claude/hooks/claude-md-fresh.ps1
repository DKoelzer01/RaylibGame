# (#1911) SessionStart hook: a session started in a checkout on an old branch loads that branch's CLAUDE.md and misses the
# rules added on staging since. Compare the cwd's CLAUDE.md with origin/staging's (fetched first with a 5 s limit, #3612;
# on a timeout the local ref is used).
#   same as staging                     -> print nothing
#   an older staging version            -> print staging's CLAUDE.md; a SessionStart hook's stdout becomes context
#   neither (the branch edited it)      -> one line: it differs, and how to see the diff
$ErrorActionPreference = 'SilentlyContinue'
$cwd = $null
$evt = ''
$src = ''
try { $in = [Console]::In.ReadToEnd() | ConvertFrom-Json; $cwd = $in.cwd; $evt = [string]$in.hook_event_name; $src = [string]$in.source } catch {}
# (#3612) Also registered for SubagentStart (context only, JSON additionalContext). Stands down there while the user-level
# runner is installed (its copy runs staging's version; one injection per subagent).
if ($evt -eq 'SubagentStart' -and -not $env:RAYLIBGAME_HOOK_RUNNER -and (Test-Path (Join-Path $env:USERPROFILE '.claude\hooks\rg-run-current.ps1'))) { exit 0 }
$script:msg = New-Object System.Collections.Generic.List[string]
function Emit([string]$s) { $script:msg.Add($s) }
if (-not $cwd) { $cwd = (Get-Location).Path }
$root = git -C $cwd rev-parse --show-toplevel 2>$null
if (-not $root) { exit 0 }
$f = Join-Path $root 'CLAUDE.md'
if (-not (Test-Path $f)) { exit 0 }
$ref = 'origin/staging'
# (#3612) Fetch the ref first, with a hard 5 s limit, so a stale local origin/staging does not hide new rules. Fail open:
# on a timeout or any error, carry on with the local ref as before.
try {
    $psi = New-Object System.Diagnostics.ProcessStartInfo
    $psi.FileName = 'git'
    $psi.Arguments = 'fetch -q origin staging'
    $psi.WorkingDirectory = $root
    $psi.UseShellExecute = $false
    $psi.CreateNoWindow = $true
    $psi.RedirectStandardOutput = $true
    $psi.RedirectStandardError = $true
    $proc = [System.Diagnostics.Process]::Start($psi)
    $null = $proc.StandardOutput.ReadToEndAsync()
    $null = $proc.StandardError.ReadToEndAsync()
    if (-not $proc.WaitForExit(5000)) { try { $proc.Kill() } catch {} }
} catch {}
$want = git -C $root rev-parse --verify -q "${ref}:CLAUDE.md" 2>$null
if (-not $want) { exit 0 }
# (#3584) Already current (same content as the ref, line endings aside): inject nothing. A plain diff of the working file
# against the ref does not depend on the blob-hash filters below, so a checkout that is current never gets the file twice.
git -C $root diff --quiet --ignore-cr-at-eol $ref -- CLAUDE.md 2>$null
if ($LASTEXITCODE -eq 0) { exit 0 }
# hash-object applies the checkout filters (CRLF), so this is the blob the file would commit as
$have = git -C $root hash-object -- $f 2>$null
if (-not $have -or $have -eq $want) { exit 0 }
# Blobs CLAUDE.md had on staging: "--raw" lines read ":100644 100644 <old> <new> M<TAB>CLAUDE.md" (full hashes with --no-abbrev).
$old = @{}
foreach ($line in (git -C $root log -200 --format= --raw --no-abbrev $ref -- CLAUDE.md 2>$null)) {
    $p = $line -split '\s+'
    if ($p.Count -ge 4) { $old[$p[2]] = 1; $old[$p[3]] = 1 }
}
$branch = git -C $root rev-parse --abbrev-ref HEAD 2>$null
if ($old.ContainsKey($have) -and $src -eq 'compact') {
    # After a compaction the stale file is ~20K chars of reload on every compaction: a pointer, one Read away.
    Emit "NOTE (#1911): the CLAUDE.md loaded above is an OLD version (this checkout is on '$branch'). Read the current one with: git show ${ref}:CLAUDE.md"
} elseif ($old.ContainsKey($have)) {
    $text = (git -C $root show "${ref}:CLAUDE.md" 2>$null) -join "`n"
    Emit "NOTE (#1911): the CLAUDE.md loaded above is an OLD version (this checkout is on '$branch'). $ref's CLAUDE.md below is current and supersedes it where they differ:"
    Emit ''
    Emit $text
} else {
    Emit "NOTE (#1911): this checkout's CLAUDE.md ('$branch') differs from ${ref}'s (edited on this branch, or $ref is older). See: git diff $ref -- CLAUDE.md"
}
$outText = $script:msg -join "`n"
if ($evt -eq 'SubagentStart') {
    $o = [ordered]@{ hookSpecificOutput = [ordered]@{ hookEventName = 'SubagentStart'; additionalContext = $outText } }
    Write-Output ($o | ConvertTo-Json -Depth 5 -Compress)
} else {
    Write-Output $outText
}
exit 0
