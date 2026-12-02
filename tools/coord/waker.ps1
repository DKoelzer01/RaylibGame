# Session waker, PC half (#2951 part 3): which idle background sessions have work waiting, one line each.
#   powershell -NoProfile -File tools/coord/waker.ps1 [-Loop] [-IdleMinutes 10] [-EveryMinutes 60]
# Prints "<session name><TAB><message>" per session to wake; the Waker session (a small background session) runs this
# under Monitor with -Loop and forwards each line with SendMessage. Without -Loop: one pass, then exit.
# - Work: the session's own code_worker jobs that finished since it started (server outbox, tools/watcher/watcher.py,
#   http://192.168.4.29:8787/watcher/outbox.json), and the first open item of its area's queue that its
#   build/session-blocked.txt does not validly block (stop-guard-queue.ps1, the stop guard's own rules).
# - Who: background sessions only (never interactive ones: the user's), idle for IdleMinutes+, woken at most once per
#   EveryMinutes, and only names allowed in %USERPROFILE%\RaylibGame\build\waker.conf: lines "allow <name>" or "allow *",
#   "pause" stops all waking, and so does a file build\stop-all-work next to it (#2966, the user's global pause). No file = nobody is woken (parking a session = taking its line out).
# - State (idle-since, last wake, jobs reported): %LOCALAPPDATA%\raylibgame-waker\state.json.
param([switch]$Loop, [int]$IdleMinutes = 10, [int]$EveryMinutes = 60, [int]$PollSeconds = 120,
      [string]$Conf = (Join-Path $env:USERPROFILE 'RaylibGame\build\waker.conf'),
      [string]$Outbox = 'http://192.168.4.29:8787/watcher/outbox.json',
      [string]$StateFile = (Join-Path $env:LOCALAPPDATA 'raylibgame-waker\state.json'),
      [string]$AgentsJson = '')   # tests: a file standing in for `claude agents --json`
$ErrorActionPreference = 'Stop'
. (Join-Path $PSScriptRoot '../../.claude/hooks/stop-guard-queue.ps1')

function Get-Allowed {
    if (-not (Test-Path $Conf)) { return @() }
    # (#2966) the user's global pause, next to waker.conf (RaylibGame\build\stop-all-work): nobody is woken
    if (Test-Path (Join-Path (Split-Path $Conf) 'stop-all-work')) { return @() }
    $names = @()
    foreach ($l in (Get-Content $Conf)) {
        $l = $l.Trim()
        if ($l -eq 'pause') { return @() }
        if ($l -match '^allow\s+(.+)$') { $names += $Matches[1].Trim() }
    }
    return $names
}

function Get-Transcript($cwd, $sid) {
    $dir = ($cwd -replace '[:\\/.]', '-')
    return Join-Path $env:USERPROFILE ".claude\projects\$dir\$sid.jsonl"
}

function Invoke-Pass($state) {
    $allowed = @(Get-Allowed)
    if (-not $allowed) { return }
    $agents = if ($AgentsJson) { Get-Content $AgentsJson -Raw | ConvertFrom-Json } else { (& claude agents --json 2>$null) -join "`n" | ConvertFrom-Json }
    $box = $null
    try { $box = Invoke-RestMethod -Uri $Outbox -TimeoutSec 15 } catch { return }
    $now = [DateTimeOffset]::UtcNow.ToUnixTimeSeconds()
    foreach ($a in @($agents)) {
        if ($a.kind -ne 'background' -or -not $a.name) { continue }
        if ($allowed -notcontains '*' -and $allowed -notcontains $a.name) { continue }
        $sid = "$($a.sessionId)"
        if ($a.status -ne 'idle') { $state.idle.PSObject.Properties.Remove($sid); continue }
        if (-not $state.idle.$sid) { $state.idle | Add-Member -NotePropertyName $sid -NotePropertyValue $now -Force }
        if ($now - [int64]$state.idle.$sid -lt $IdleMinutes * 60) { continue }
        if ($state.woke.$sid -and $now - [int64]$state.woke.$sid -lt $EveryMinutes * 60) { continue }

        $parts = @()
        $started = [int64]($a.startedAt / 1000)
        $jobs = @($box.jobs | Where-Object { $_.session -eq $a.name -and -not $state.jobs.($_.id) -and
            [DateTimeOffset]::Parse($_.finished).ToUnixTimeSeconds() -ge $started })
        if ($jobs) { $parts += "code_worker job(s) finished: " + (($jobs | ForEach-Object { "$($_.id) $($_.name) ($($_.status))" }) -join '; ') + "; read each with code_worker_status(job)" }

        $cwd = "$($a.cwd)" -replace '\\', '/'
        $area = Get-SessionArea $cwd (Get-Transcript "$($a.cwd)" $sid)
        if ($area -and $box.queues.$area) {
            $skip = @()
            $bf = Join-Path $cwd 'build/session-blocked.txt'
            if (Test-Path $bf) {
                $isLive = { param($kind, $id)
                    if ($kind -eq 'run') { $s = & gh run view $id --repo DKoelzer01/RaylibGame --json status --jq .status 2>$null; return ($s -and $s -ne 'completed') }
                    return ((& gh api "repos/DKoelzer01/RaylibGame/issues/$id" --jq .state 2>$null) -eq 'open') }
                $skip = @(Get-ValidBlocks @(Get-Content $bf) $isLive)
            }
            $item = @($box.queues.$area | Where-Object { $skip -notcontains "$($_.n)" }) | Select-Object -First 1
            if ($item) { $parts += "your queue ($area) has an open item: $($item.line) (my_queue(area=`"$area`") lists the rest)" }
        }
        if (-not $parts) { continue }
        foreach ($j in $jobs) { $state.jobs | Add-Member -NotePropertyName $j.id -NotePropertyValue $now -Force }
        $state.woke | Add-Member -NotePropertyName $sid -NotePropertyValue $now -Force
        $msg = "WAKE (session watcher, #2951): " + ($parts -join '. ') + ". Take it now (CLAUDE.md, Don't wait); if it is blocked, record that in build/session-blocked.txt and stop."
        Write-Output ("{0}`t{1}" -f $a.name, $msg)
    }
    # Forget reported jobs after 2 days.
    foreach ($p in @($state.jobs.PSObject.Properties)) { if ($now - [int64]$p.Value -gt 172800) { $state.jobs.PSObject.Properties.Remove($p.Name) } }
}

$state = $null
if (Test-Path $StateFile) { try { $state = Get-Content $StateFile -Raw | ConvertFrom-Json } catch { } }
if (-not $state) { $state = [pscustomobject]@{} }
foreach ($k in 'idle', 'woke', 'jobs') { if (-not $state.$k) { $state | Add-Member -NotePropertyName $k -NotePropertyValue ([pscustomobject]@{}) -Force } }
do {
    try { Invoke-Pass $state } catch { [Console]::Error.WriteLine("waker: $($_.Exception.Message)") }
    New-Item -ItemType Directory -Force (Split-Path $StateFile) | Out-Null
    $state | ConvertTo-Json -Depth 5 | Set-Content $StateFile
    if ($Loop) { Start-Sleep -Seconds $PollSeconds }
} while ($Loop)
