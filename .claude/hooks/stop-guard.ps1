# Stop hook, #2466 (process audit tier 1): a topic session may not end its turn on announced work.
# 22 of ~101 idle session-hours in the 2026-11-29 audit were turns ending on "Next: X" with no tool call.
# - Runs for topic sessions: a cwd under .claude/worktrees/ or a sibling checkout RaylibGame-<name> (lod, terrain, p10, c9, art...);
#   the user's own session at the repo root (a folder named RaylibGame) and RAYLIBGAME_STOP_GUARD=0 stop freely.
# - The last assistant message names work it has not done (stop-guard-classify.ps1) -> the stop is refused with a one-line
#   reason. A message with no announcement may end; one that does is refused unless it says the queue is finished ("every item done or blocked", "queue empty").
# - Loop guard: at most 3 refusals in a row per session (the count resets when a stop is allowed or after 30 minutes);
#   every refusal and cap release is logged to $env:TEMP/stop-guard.log.
# TODO (#2466 item 1): also refuse when the board lookup returns a Ready issue for the session's area (no lookup yet).
# Fails open: any error lets the stop through.
$ErrorActionPreference = 'Stop'
try {
    . (Join-Path $PSScriptRoot 'stop-guard-classify.ps1')
    $raw = [Console]::In.ReadToEnd()
    if (-not $raw) { exit 0 }
    $in = $raw | ConvertFrom-Json
    if ($env:RAYLIBGAME_STOP_GUARD -eq '0') { exit 0 }
    $cwd = ("$($in.cwd)" -replace '\\', '/')
    # Topic sessions: Claude-made worktrees and the sibling checkouts (RaylibGame-lod, -terrain, -p10, -c9, -art...). Not the
    # user's own session at the repo root (a folder named exactly RaylibGame).
    if ($cwd -notmatch '/\.claude/worktrees/' -and $cwd -notmatch '/RaylibGame-[^/]+(/|$)') { exit 0 }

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
    $hit = Test-StopAnnounce $text
    if (-not $hit) { Remove-Item $state -ErrorAction SilentlyContinue; exit 0 }

    $n = 0
    if (Test-Path $state) {
        $age = (Get-Date) - (Get-Item $state).LastWriteTime
        if ($age.TotalMinutes -lt 30) { $n = [int](Get-Content $state -ErrorAction SilentlyContinue) }
    }
    if ($n -ge 3) {
        Add-Content $log "$(Get-Date -Format s) $sid cap reached after $n refusals; stop allowed ('$hit')"
        Remove-Item $state -ErrorAction SilentlyContinue
        exit 0
    }
    Set-Content $state ($n + 1)
    Add-Content $log "$(Get-Date -Format s) $sid refused ($($n + 1)/3): '$hit'"
    $reason = "Your last message names work you have not done ('$hit'). Do it now, or take the next Ready issue of your area (CLAUDE.md, Don't wait). To stop, say which queue items are done or blocked, and on what."
    @{ decision = 'block'; reason = $reason } | ConvertTo-Json -Compress
    exit 0
} catch { exit 0 }
