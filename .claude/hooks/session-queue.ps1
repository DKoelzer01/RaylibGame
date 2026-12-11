# SessionStart hook (#2951): a topic session starts knowing its area and its next queue item, so it does not end its
# first turn without work. Same scope and lookups as the stop guard's queue half (stop-guard-queue.ps1): topic sessions
# only (worktrees, RaylibGame-<name> checkouts), area from build/session-area.txt or docs/queues/areas.txt, the queue
# from origin/staging. A fresh session has no transcript yet, so a checkout matched only by a "prompt:" line gets no area.
# Prints one or two lines of context; prints nothing for an unknown area. Budget 6 s; fails open (prints nothing).
$ErrorActionPreference = 'Stop'
try {
    $raw = [Console]::In.ReadToEnd()
    if (-not $raw) { exit 0 }
    $in = $raw | ConvertFrom-Json
    $cwd = ("$($in.cwd)" -replace '\\', '/')
    if ($cwd -notmatch '/\.claude/worktrees/' -and $cwd -notmatch '/RaylibGame-[^/]+(/|$)') { exit 0 }
    . (Join-Path $PSScriptRoot 'stop-guard-queue.ps1')
    $area = Get-SessionArea $cwd "$($in.transcript_path)"
    if (-not $area) { exit 0 }
    $sw = [Diagnostics.Stopwatch]::StartNew()
    $isOpen = {
        param($n)
        if ($env:RAYLIBGAME_STOP_GUARD_OPEN) { return (@($env:RAYLIBGAME_STOP_GUARD_OPEN -split ',') -contains $n) } # tests
        if ($sw.Elapsed.TotalSeconds -gt 6) { return $false }
        $j = & gh issue view $n --repo DKoelzer01/RaylibGame --json state,labels 2>$null | ConvertFrom-Json
        if (-not $j) { return $false }
        return ($j.state -eq 'OPEN' -and -not ($j.labels | Where-Object { $_.name -eq 'fixed in open PR' }))
    }
    $skip = @()
    $skipFile = Join-Path $cwd 'build/session-blocked.txt'
    if (Test-Path $skipFile) { $skip = @(Get-Content $skipFile | ForEach-Object { if ($_ -match '#(\d+)') { $Matches[1] } }) }
    $item = Select-OpenQueueItem (Get-QueueText $cwd $area) $skip $isOpen
    if ($item) {
        Write-Output "QUEUE (#2951): your area is '$area'; its next open item is $item. After the task you were given, take it (my_queue(area=`"$area`") lists the rest; CLAUDE.md, Don't wait)."
    } else {
        Write-Output "QUEUE (#2951): your area is '$area'; my_queue(area=`"$area`") shows no open item right now."
    }
    exit 0
} catch { exit 0 }
