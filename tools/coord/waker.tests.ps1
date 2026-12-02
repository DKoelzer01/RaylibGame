# Tests for tools/coord/waker.ps1 (#2951). Run: powershell -NoProfile -File tools/coord/waker.tests.ps1
# Fake agents list, outbox and conf in a temp folder; no real session, network or gh call. Exit code = failures.
$fail = 0
function Check($name, $ok) { if ($ok) { Write-Host "ok   $name" } else { Write-Host "FAIL $name"; $script:fail++ } }
$w = Join-Path $PSScriptRoot 'waker.ps1'
$t = Join-Path $env:TEMP ("waker-test-" + [guid]::NewGuid().ToString('N').Substring(0, 8))
$cwd = Join-Path $t 'RaylibGame-demo'
New-Item -ItemType Directory -Force (Join-Path $cwd 'build') | Out-Null
Set-Content (Join-Path $cwd 'build/session-area.txt') 'demo'
$conf = Join-Path $t 'waker.conf'; $agents = Join-Path $t 'agents.json'; $box = Join-Path $t 'outbox.json'; $st = Join-Path $t 'state.json'
$started = [DateTimeOffset]::UtcNow.AddHours(-1).ToUnixTimeMilliseconds()
function Set-Agents($status = 'idle', $kind = 'background', $name = 'Demo') {
    ConvertTo-Json -Depth 3 @(@{ kind = $kind; name = $name; status = $status; sessionId = 'sid-1'; cwd = $cwd; startedAt = $started }) | Set-Content $agents
}
$fin = [DateTimeOffset]::UtcNow.AddMinutes(-5).ToString("yyyy-MM-ddTHH:mm:ssZ")
$old = [DateTimeOffset]::UtcNow.AddHours(-3).ToString("yyyy-MM-ddTHH:mm:ssZ")
@{ jobs = @(@{ id = 'J1'; name = 'fix-a'; session = 'Demo'; status = 'tests_pass'; finished = $fin },
            @{ id = 'J0'; name = 'before-start'; session = 'Demo'; status = 'tests_pass'; finished = $old },
            @{ id = 'J2'; name = 'other'; session = 'Other'; status = 'tests_pass'; finished = $fin })
   queues = @{ demo = @(@{ n = 10; line = '#10 first item' }, @{ n = 12; line = '#12 second item' }) } } | ConvertTo-Json -Depth 5 | Set-Content $box
$uri = ([Uri]$box).AbsoluteUri
function Run([int]$every = 60) {
    (& powershell -NoProfile -ExecutionPolicy Bypass -File $w -IdleMinutes 0 -EveryMinutes $every -Conf $conf -Outbox $uri -StateFile $st -AgentsJson $agents) -join "`n"
}

Set-Agents
Check "no waker.conf: nobody is woken" ((Run) -eq '')
Set-Content $conf "# test`nallow Demo"
$o = Run
Check "an idle allowed session is woken with its finished job" ($o -match "^Demo`t" -and $o -match 'J1 fix-a \(tests_pass\)')
Check "a job that finished before the session started is not reported" ($o -notmatch 'J0')
Check "another session's job is not reported" ($o -notmatch 'J2')
Check "the first open queue item is named" ($o -match '#10 first item' -and $o -match 'my_queue\(area="demo"\)')
Check "a second pass within the hour wakes nobody" ((Run) -eq '')
$o = Run 0
Check "after the interval: the queue item again, the job not twice" ($o -match '#10 first item' -and $o -notmatch 'J1')
Set-Content (Join-Path $cwd 'build/session-blocked.txt') "#10 waits on the user ($((Get-Date).ToString('yyyy-MM-dd')))"
Check "a validly blocked item is skipped for the next one" ((Run 0) -match '#12 second item')
Set-Agents 'busy'
Check "a busy session is not woken" ((Run 0) -eq '')
Set-Agents 'idle' 'interactive'
Check "an interactive session (the user's) is not woken" ((Run 0) -eq '')
Set-Agents 'idle' 'background' 'Parked'
Check "a session not in waker.conf is not woken" ((Run 0) -eq '')
Set-Agents
Set-Content $conf "allow *`npause"
Check "pause wakes nobody" ((Run 0) -eq '')
Set-Content $conf "allow *"
Check "allow * wakes any background session" ((Run 0) -match "^Demo`t")
Set-Content (Join-Path $t 'stop-all-work') 'paused'
Check "stop-all-work next to waker.conf wakes nobody (#2966)" ((Run 0) -eq '')
Remove-Item (Join-Path $t 'stop-all-work')
Check "deleting stop-all-work resumes waking" ((Run 0) -match "^Demo`t")
Remove-Item -Recurse -Force $t -ErrorAction SilentlyContinue
Write-Host "$fail failed"
exit $fail
