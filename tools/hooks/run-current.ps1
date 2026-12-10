# Runs a RaylibGame guard hook from origin/staging, not from the session's own checkout (#2951).
# A session in a stale checkout (RaylibGame-c9 ran 31-hour-old hooks) missed every guard fix since; registered in the USER
# settings (~/.claude/settings.json, tools/hooks/install-user-hooks.ps1), this runs the newest hook for every session.
#   powershell -NoProfile -File run-current.ps1 <hook-name>     e.g. stop-guard, machine-guard, session-queue
# - Only for RaylibGame checkouts (the cwd is under C:\Users\dewey\RaylibGame*): other projects pass at once.
# - CLAUDE_LOCAL=1 (claude-local sessions, #2929) passes: their hooks are their own.
# - The hooks folder of origin/staging (tree id) is extracted once into %LOCALAPPDATA%\raylibgame-hooks\<tree>\ with
#   git archive; a new tree id (staging changed the hooks) extracts again. Old trees are pruned after 7 days.
# - Fails open: no git, no origin/staging or no such hook there -> the checkout's own .claude/hooks/<hook>.ps1, else exit 0.
param([Parameter(Mandatory = $true)][string]$Hook)
$ErrorActionPreference = 'Stop'
$raw = [Console]::In.ReadToEnd()
try {
    if ($env:CLAUDE_LOCAL -eq '1') { exit 0 }
    $in = $null
    try { $in = $raw | ConvertFrom-Json } catch { }
    $cwd = if ($in -and $in.cwd) { "$($in.cwd)" } elseif ($env:CLAUDE_PROJECT_DIR) { $env:CLAUDE_PROJECT_DIR } else { (Get-Location).Path }
    $cwdN = $cwd -replace '\\', '/'
    $root = if ($env:RAYLIBGAME_ROOT) { $env:RAYLIBGAME_ROOT } else { Join-Path $env:USERPROFILE 'RaylibGame' }
    $rootN = ($root -replace '\\', '/').TrimEnd('/')
    if (-not $cwdN.StartsWith($rootN, [StringComparison]::OrdinalIgnoreCase)) { exit 0 }

    $file = ''
    try {
        $ErrorActionPreference = 'Continue' # git's stderr must not throw
        $tree = (& git -C $root rev-parse 'origin/staging:.claude/hooks' 2>$null)
        $ErrorActionPreference = 'Stop'
        if ($LASTEXITCODE -eq 0 -and $tree -match '^[0-9a-f]{40}$') {
            $base = Join-Path $env:LOCALAPPDATA 'raylibgame-hooks'
            $dir = Join-Path $base $tree.Substring(0, 12)
            if (-not (Test-Path (Join-Path $dir '.done'))) {
                # Extract into a private folder and rename it into place: hooks of parallel sessions never see half a tree.
                $tmp = Join-Path $base ("tmp-" + [guid]::NewGuid().ToString('N'))
                New-Item -ItemType Directory -Force $tmp | Out-Null
                $tar = Join-Path $tmp 'h.tar'
                $ErrorActionPreference = 'Continue'
                # tools/slot.sh: machine-guard calls ../../tools/slot.sh (it finds the lock from the cwd's git dir, not its own path)
                & git -C $root archive -o $tar origin/staging .claude/hooks tools/slot.sh 2>$null
                # Windows' own tar (bsdtar): Git's GNU tar, first on a session's PATH, reads "C:\..." as a remote host
                if ($LASTEXITCODE -eq 0) { & (Join-Path $env:SystemRoot 'System32\tar.exe') -xf $tar -C $tmp 2>$null }
                $ErrorActionPreference = 'Stop'
                Remove-Item $tar -ErrorAction SilentlyContinue
                if (Test-Path (Join-Path $tmp '.claude/hooks')) {
                    Set-Content (Join-Path $tmp '.done') $tree
                    try { Rename-Item $tmp $dir } catch { } # another session won the race: use its copy
                }
                if (Test-Path $tmp) { Remove-Item -Recurse -Force $tmp -ErrorAction SilentlyContinue }
                # Prune trees not used for 7 days (the folder's write time is its extraction).
                Get-ChildItem $base -Directory -ErrorAction SilentlyContinue |
                    Where-Object { $_.FullName -ne $dir -and $_.LastWriteTime -lt (Get-Date).AddDays(-7) } |
                    ForEach-Object { Remove-Item -Recurse -Force $_.FullName -ErrorAction SilentlyContinue }
            }
            $f = Join-Path $dir ".claude/hooks/$Hook.ps1"
            if (Test-Path $f) { $file = $f }
        }
    } catch { $file = '' }
    if (-not $file) {
        $f = Join-Path $cwd ".claude/hooks/$Hook.ps1"
        if (Test-Path $f) { $file = $f }
    }
    if (-not $file) { exit 0 }
    # The hooks read their input with [Console]::In.ReadToEnd(): hand them the bytes this runner already read.
    [Console]::SetIn((New-Object IO.StringReader $raw))
    $env:RAYLIBGAME_HOOK_RUNNER = '1' # the hook runs; its project-settings twin sees no marker and stands down
    $global:LASTEXITCODE = 0
    & $file
    exit $LASTEXITCODE
} catch { exit 0 }
