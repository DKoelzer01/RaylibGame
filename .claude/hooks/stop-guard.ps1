# Stop hook, #2466 (process audit tier 1): a topic session may not end its turn on announced work.
# 22 of ~101 idle session-hours in the 2026-11-29 audit were turns ending on "Next: X" with no tool call.
# - Runs for topic sessions: a cwd under .claude/worktrees/ or a sibling checkout RaylibGame-<name> (lod, terrain, p10, c9, art...);
#   the user's own session at the repo root (a folder named RaylibGame) and RAYLIBGAME_STOP_GUARD=0 stop freely.
# - (#2966) While RaylibGame/build/stop-all-work exists (the user's pause), every session stops freely.
# - The last assistant message names work it has not done (stop-guard-classify.ps1) -> the stop is refused with a one-line
#   reason. A message with no announcement may end; one that does is refused unless it says the queue is finished ("every item done or blocked", "queue empty").
# - Loop guard: at most 3 refusals in a row per session (the count resets when a stop is allowed or after 30 minutes);
#   every refusal and cap release is logged to $env:TEMP/stop-guard.log.
# (#2560) Queue check: stop-guard-queue.ps1. At every Stop the session's docs/queues/<area>.txt (area from build/session-area.txt or docs/queues/areas.txt; read from origin/staging) is looked at: an open item not marked (blocked and not in build/session-blocked.txt refuses the stop, whatever the message says.
# Fails open: any error lets the stop through.
$ErrorActionPreference = 'Stop'
# (#2929) claude-local (the user's session on the local model, CLAUDE_LOCAL=1) stops freely
if ($env:CLAUDE_LOCAL -eq '1') { exit 0 }
try {
    # (#2951) The user-level runner (tools/hooks/install-user-hooks.ps1) runs staging's copy: the project copy stands down.
    if (-not $env:RAYLIBGAME_HOOK_RUNNER -and (Test-Path (Join-Path $env:USERPROFILE '.claude\hooks\rg-run-current.ps1'))) { exit 0 }
    . (Join-Path $PSScriptRoot 'stop-guard-classify.ps1')
    . (Join-Path $PSScriptRoot 'stop-guard-queue.ps1')
    $raw = [Console]::In.ReadToEnd()
    if (-not $raw) { exit 0 }
    $in = $raw | ConvertFrom-Json
    if ($env:RAYLIBGAME_STOP_GUARD -eq '0') { exit 0 }
    $cwd = ("$($in.cwd)" -replace '\\', '/')
    # (#2966) The user's global pause: <main checkout>/build/stop-all-work lets every session stop (the waker reads it
    # too). The main checkout is the folder above .claude/worktrees/, or RaylibGame next to a sibling RaylibGame-<name>.
    $stopAll = $env:RAYLIBGAME_STOP_ALL_FILE   # tests
    if (-not $stopAll) {
        if ($cwd -match '^(.*?)/\.claude/worktrees/') { $stopAll = "$($Matches[1])/build/stop-all-work" }
        elseif ($cwd -match '^(.*)/RaylibGame-[^/]+(/|$)') { $stopAll = "$($Matches[1])/RaylibGame/build/stop-all-work" }
    }
    if ($stopAll -and (Test-Path -LiteralPath $stopAll)) { exit 0 }
    # Topic sessions: Claude-made worktrees and the sibling checkouts (RaylibGame-lod, -terrain, -p10, -c9, -art...). Not the
    # user's own session at the repo root (a folder named exactly RaylibGame).
    if ($cwd -notmatch '/\.claude/worktrees/' -and $cwd -notmatch '/RaylibGame-[^/]+(/|$)') { exit 0 }
    # (#2560) A restart is pending (tools/coord/cycle_session.sh request <name> wrote the marker): let the session end its turn,
    # or the restart always finds it busy. The restart removes the marker.
    if (Test-Path -LiteralPath "$cwd/build/restart-requested") { exit 0 }

    $text = "$($in.last_assistant_message)"
    if (-not $text -and $in.transcript_path -and (Test-Path $in.transcript_path)) {
        $last = ''
        foreach ($line in (Get-Content $in.transcript_path -Tail 40)) {
            try {
                $o = $line | ConvertFrom-Json
                if ($o.type -eq 'assistant' -and $o.message.content) {
                    $t = ($o.message.content | Where-Object { $_.type -eq 'text' } | ForEach-Object { $_.text }) -join "`n"
                    if ($t) { $last = $t }
                }
            } catch { }
        }
        $text = $last
    }

    $sid = "$($in.session_id)" -replace '[^A-Za-z0-9_-]', ''
    $state = Join-Path $env:TEMP "stop-guard-$sid.count"
    $log = Join-Path $env:TEMP 'stop-guard.log'
    # (#2951) A background tools/cw-wait.sh is watching this session's code_worker jobs: it touches its file every poll and
    # Claude Code wakes the session when it exits, so ending the turn now is waiting, not idling. Stale (> 3 min) = dead.
    $wait = Join-Path $env:TEMP "cw-wait-$sid.txt"
    if ($sid -and (Test-Path -LiteralPath $wait) -and ((Get-Date) - (Get-Item -LiteralPath $wait).LastWriteTime).TotalMinutes -lt 3) {
        Remove-Item $state -ErrorAction SilentlyContinue
        exit 0
    }
    $hit = Test-StopAnnounce $text
    # (#2560) The queue decides first: an open, unblocked item in the session's queue file refuses the stop whatever the
    # message says ("Queue empty." included). Unknown area, no gh or a slow lookup (budget 6 s of the hook's 10): no queue check.
    $qitem = ''
    try {
        $area = Get-SessionArea $cwd "$($in.transcript_path)"
        if ($area) {
            $sw = [Diagnostics.Stopwatch]::StartNew()
            $skipFile = Join-Path $cwd 'build/session-blocked.txt'
            $skip = @()
            if (Test-Path $skipFile) {
                # (#2560) the blocked list is the session's own word: only lines whose reason still holds count (Get-ValidBlocks)
                $isLive = {
                    param($kind, $id)
                    if ($env:RAYLIBGAME_STOP_GUARD_LIVE) { return (@($env:RAYLIBGAME_STOP_GUARD_LIVE -split ',') -contains $id) } # tests
                    if ($sw.Elapsed.TotalSeconds -gt 4) { return $true } # out of budget: believe the line
                    if ($kind -eq 'run') { $s = & gh run view $id --repo DKoelzer01/RaylibGame --json status --jq .status 2>$null; return ($s -and $s -ne 'completed') }
                    $s = & gh api "repos/DKoelzer01/RaylibGame/issues/$id" --jq .state 2>$null
                    return ($s -eq 'open')
                }
                $skip = @(Get-ValidBlocks @(Get-Content $skipFile) $isLive)
            }
            $isOpen = {
                param($n)
                if ($env:RAYLIBGAME_STOP_GUARD_OPEN) { return (@($env:RAYLIBGAME_STOP_GUARD_OPEN -split ',') -contains $n) } # tests: these issues are open
                if ($sw.Elapsed.TotalSeconds -gt 6) { return $false }
                $j = & gh issue view $n --repo DKoelzer01/RaylibGame --json state,labels 2>$null | ConvertFrom-Json
                if (-not $j) { return $false }
                return ($j.state -eq 'OPEN' -and -not ($j.labels | Where-Object { $_.name -eq 'fixed in open PR' }))
            }
            $qitem = Select-OpenQueueItem (Get-QueueText $cwd $area) $skip $isOpen
        }
    } catch { $qitem = ''; Add-Content (Join-Path $env:TEMP "stop-guard.log") "$(Get-Date -Format s) queue check failed: $($_.Exception.Message)" }
    if (-not $hit -and -not $qitem) { Remove-Item $state -ErrorAction SilentlyContinue; exit 0 }
    if (-not $hit) { $hit = "queue: $qitem" }

    # (#2560, user 2026-11-30) The refusal count resets only when the transcript shows a tool call since the last refusal: a session
    # that answers with text only ("still waiting") keeps counting toward the cap, one that works is not capped. Cap: 5.
    # State file: "<refusals> <transcript bytes at the last refusal>".
    $cap = 5
    $n = 0; $off = 0
    if (Test-Path $state) {
        $age = (Get-Date) - (Get-Item $state).LastWriteTime
        if ($age.TotalMinutes -lt 30) {
            $parts = @((Get-Content $state -ErrorAction SilentlyContinue) -split '\s+')
            $n = [int]$parts[0]; if ($parts.Count -gt 1) { $off = [int64]$parts[1] }
        }
    }
    $size = 0
    if ($in.transcript_path -and (Test-Path $in.transcript_path)) {
        $size = (Get-Item $in.transcript_path).Length
        if ($n -gt 0 -and $size -gt $off) {
            $fs = [IO.File]::Open($in.transcript_path, 'Open', 'Read', 'ReadWrite')
            try { [void]$fs.Seek($off, 'Begin'); $buf = New-Object byte[] ($size - $off); [void]$fs.Read($buf, 0, $buf.Length) } finally { $fs.Dispose() }
            if ([Text.Encoding]::UTF8.GetString($buf) -match '"type"\s*:\s*"tool_use"') { $n = 0 }
        }
    }
    if ($n -ge $cap) {
        Add-Content $log "$(Get-Date -Format s) $sid cap reached after $n refusals with no tool call; stop allowed ('$hit')"
        Remove-Item $state -ErrorAction SilentlyContinue
        exit 0
    }
    Set-Content $state "$($n + 1) $size"
    Add-Content $log "$(Get-Date -Format s) $sid refused ($($n + 1)/$cap): '$hit'"
    # (#2951) Waiting on code_worker is a legal stop, but only with a watcher that wakes the session again.
    $waitHint = " Waiting on code_worker jobs? Run tools/cw-wait.sh <job-id>... in the background (run_in_background): you may stop while it runs and are woken when they finish."
    if ($qitem) {
        $reason = "Your queue ($area) has an open item: $qitem. Take it now (CLAUDE.md, Don't wait; my_queue(area=`"$area`") lists the rest). If it is blocked, add its number and the reason to build/session-blocked.txt and comment on the issue; then you may stop." + $waitHint
    } elseif ($area) {
        $reason = "Your last message names work you have not done ('$hit'). Do it now, or take the next item of my_queue(area=`"$area`") (CLAUDE.md, Don't wait). To stop, say which queue items are done or blocked, and on what." + $waitHint
    } else {
        $reason = "Your last message names work you have not done ('$hit'). Do it now, or take the next Ready issue of your area (CLAUDE.md, Don't wait). To stop, say which queue items are done or blocked, and on what." + $waitHint
    }
    @{ decision = 'block'; reason = $reason } | ConvertTo-Json -Compress
    exit 0
} catch { exit 0 }
