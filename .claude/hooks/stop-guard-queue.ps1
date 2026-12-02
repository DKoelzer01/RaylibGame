# Queue half of the Stop hook (#2560): a session may not end its turn while its docs/queues/<area>.txt has an open,
# unblocked item, whatever its last message says. Tests: stop-guard.tests.ps1.

# The first queue line whose issue is open and not skipped, or ''.
#   $queueText  the queue file ("#N note" per line, first = next; a line with "(blocked" is blocked)
#   $skip       issue numbers the session declared blocked (build/session-blocked.txt)
#   $isOpen     scriptblock: issue number -> $true when the issue is open and not waiting on a merge (label "fixed in open PR")
#   $max        how many open-looking lines to look at (each lookup is a network call)
function Select-OpenQueueItem([string]$queueText, [string[]]$skip, [scriptblock]$isOpen, [int]$max = 4) {
    $looked = 0
    foreach ($line in ($queueText -split "`r?`n")) {
        if ($line -notmatch '^\s*#(\d+)\b') { continue }
        $n = $Matches[1]
        if ($line -match '\(blocked' -or $skip -contains $n) { continue }
        if ($looked -ge $max) { break }
        $looked++
        if (& $isOpen $n) { return $line.Trim() }
    }
    return ''
}

# The session's area: build/session-area.txt in its checkout, else the first docs/queues/areas.txt line "regex | area" whose
# regex matches the cwd. '' = unknown (the phrase check alone applies).
#   $transcript  the session's transcript file: a line "prompt:regex | area" of areas.txt matches the head of it (its first 60 KB),
#                for a checkout several sessions share (RaylibGame-c9: UI/UX and the user's own, #2911); the user's session
#                says none of it, so it stays unguarded by the queue.
function Get-SessionArea([string]$cwd, [string]$transcript = '') {
    $f = Join-Path $cwd 'build/session-area.txt'
    if (Test-Path $f) { $a = (Get-Content $f -TotalCount 1).Trim(); if ($a) { return $a } }
    $map = Join-Path $cwd 'docs/queues/areas.txt'
    if (Test-Path $map) {
        foreach ($l in (Get-Content $map)) {
            if ($l -match '^\s*#' -or $l -notmatch '\|') { continue }
            $re, $area = ($l -split '\|', 2) | ForEach-Object { $_.Trim() }
            if ($re -like 'prompt:*') {
                if ($transcript -and $area -and (Test-Path -LiteralPath $transcript)) {
                    $fs = [IO.File]::Open($transcript, 'Open', 'Read', 'ReadWrite')
                    try { $buf = New-Object byte[] ([int][Math]::Min(61440, $fs.Length)); [void]$fs.Read($buf, 0, $buf.Length) } finally { $fs.Dispose() }
                    if ([Text.Encoding]::UTF8.GetString($buf) -match $re.Substring(7)) { return $area }
                }
                continue
            }
            if ($re -and $area -and ($cwd -replace '\\', '/') -match $re) { return $area }
        }
    }
    return ''
}

# The queue file from origin/staging (a session's own checkout may be stale, #2560 gap 3/4), else the working copy.
function Get-QueueText([string]$cwd, [string]$area) {
    $ErrorActionPreference = 'Continue' # git's stderr (not a repo, no origin/staging) must not throw under the hook's 'Stop'
    $t = & git -C $cwd show "origin/staging:docs/queues/$area.txt" 2>$null
    if ($LASTEXITCODE -eq 0 -and $t) { return ($t -join "`n") }
    $f = Join-Path $cwd "docs/queues/$area.txt"
    if (Test-Path $f) { return (Get-Content $f -Raw) }
    return ''
}

# The issue numbers of build/session-blocked.txt lines that still hold (the file is the session's own word, so it is checked):
# a line blocks its first "#N" only when it is not older than 2 days and gives a reason that can still be true, i.e. it
#   - waits on the user, or on a named session (Lighting, Terrain, ... with "waiting", "waits" or "blocked"), or
#   - names another issue or PR that is still open ("#N"), or a runner run that is still queued or running (an 8+ digit id).
# "Not started, past my context limit" and the like name none of these, so the item is open again (Water, 2026-11-30).
#   $lines   the file's lines
#   $isLive  scriptblock: kind ('issue' or 'run'), id -> $true while that issue/PR is open or that run has not finished
#   $today   the date to age lines against (tests pass a fixed one)
function Get-ValidBlocks([string[]]$lines, [scriptblock]$isLive, [datetime]$today = (Get-Date)) {
    $valid = @()
    foreach ($line in $lines) {
        if ($line -notmatch '#(\d+)') { continue }
        $n = $Matches[1]
        $dates = [regex]::Matches($line, '\b(20\d\d-\d\d-\d\d)\b')
        if ($dates.Count -gt 0) {
            $d = [datetime]::MinValue
            if ([datetime]::TryParse($dates[$dates.Count - 1].Value, [ref]$d) -and ($today.Date - $d.Date).TotalDays -gt 2) { continue }
        }
        $ok = $false
        if ($line -match '(?i)\b(the )?user\b' -or
            ($line -match '(?i)\b(waiting|waits|blocked)\b' -and $line -match '(?i)\b(Lighting|Terrain|Art|Tools|UI/UX|Progression|Water|Space|Infrastructure|coordinator)\b')) { $ok = $true }
        if (-not $ok) {
            foreach ($m in [regex]::Matches($line, '#(\d+)')) {
                if ($m.Groups[1].Value -ne $n -and (& $isLive 'issue' $m.Groups[1].Value)) { $ok = $true; break }
            }
        }
        if (-not $ok) {
            foreach ($m in [regex]::Matches($line, '\b(\d{8,})\b')) {
                if (& $isLive 'run' $m.Groups[1].Value) { $ok = $true; break }
            }
        }
        if ($ok) { $valid += $n }
    }
    return $valid
}
