# Tests for the Stop hook (#2466). Run: powershell -NoProfile -File .claude/hooks/stop-guard.tests.ps1
# Exit code = number of failures.
. (Join-Path $PSScriptRoot 'stop-guard-classify.ps1')
$fail = 0
function Check($name, $ok) { if ($ok) { Write-Host "ok   $name" } else { Write-Host "FAIL $name"; $script:fail++ } }

# --- classifier
$refuse = @(
    "Done with #2433.`n`nNext: #2434 (a second start must load).",
    "PR is up. Next up is the engine editor design doc.",
    "Pushed. I'll start on #2435 now.",
    "Merged. Then I'll look at the queue.",
    "**Next:** the waiter.",
    "I am continuing with the missing phases next.",
    "I'm continuing with #2433.",
    "I'll carry on with the queue.",
    "I'll bring you the run's numbers once it finishes.",
    "Next I'll watch CI.",
    "#2414 is blocked on your OK. Next: I'll start #2434.",
    # (#2911) the phrasings that ended UI/UX's turns
    "Pausing until the Water session reports.",
    "Waiting for the runner run to finish.",
    "Done with the PR.`nRemaining: the capture and the issue comment.",
    "The next step is the contact sheet.",
    "Now doing the terrain edit.",
    "I'll wake the Space session and resubmit.",
    "I will rerun the bench.",
    "Holding on CI.",
    '"I''ll start on it now"',
    # (#5315) work after or around a schedule line
    "Next run: add ready when CI is ok",
    "Next check: 18:00, then merge the rest",
    "Next: fix it`nNext check: 18:00",
    "Next check: 18:00`nI will fix it"
)
$allow = @(
    "Every item in my queue is done or blocked: #2414 is blocked on your OK.",
    "The queue is empty.",
    "Blocked on a runner run; nothing else is ready.",
    "PR #2472 is up and green. Needs your decision on the hook.",
    "Restarting me for the handoff; the handoff file is current.",
    "Fixed it. Tests pass: 5 of 5.",
    'The classifier now refuses `I''ll carry on with the queue` and `Next: X`.',
    'It refuses "I will start on it now" as a test case; done.',
    "Paused for the woken session: its done-message resumes me.",
    "I won't touch it; I will not merge. Done.",
    # (#2951) another session's wait, described
    "From 23:08 UI/UX was waiting on two test jobs and polled them.",
    "The jobs it is waiting for are done.",
    # (#5315) a final wake-up schedule line
    "Next check: 18:00",
    "PR #12 is open.`r`n`r`nNext wake: ~06:15Z.`r`n",
    "**Next run:** 2026-12-22 08:00 CST",
    "Done.`nNext check: in 30 min",
    ""
)
foreach ($t in $refuse) { Check "refuses: $($t.Split("`n")[-1])" ((Test-StopAnnounce $t) -ne '') }
foreach ($t in $allow)  { Check "allows: $($t.Split("`n")[0])" ((Test-StopAnnounce $t) -eq '') }

# --- the hook end to end (refusal, cap, scope)
$hook = Join-Path $PSScriptRoot 'stop-guard.ps1'
$env:RAYLIBGAME_HOOK_RUNNER = '1' # (#2951) run this copy even where the user-level runner is installed
$sid = 'test' + [guid]::NewGuid().ToString('N').Substring(0, 8)
$wt = 'C:/x/.claude/worktrees/t'
function Run-Hook($cwd, $msg, $env0) {
    $h = @{ session_id = $sid; cwd = $cwd; last_assistant_message = $msg }
    if ($script:tp) { $h.transcript_path = $script:tp }
    $json = $h | ConvertTo-Json -Compress
    $env:RAYLIBGAME_STOP_GUARD = $env0
    $out = $json | powershell -NoProfile -ExecutionPolicy Bypass -File $hook
    $env:RAYLIBGAME_STOP_GUARD = $null
    return ($out -join '')
}
$announce = "Done.`nNext: #2434."
1..5 | ForEach-Object { Check "refusal $_ of 5" ((Run-Hook $wt $announce $null) -match '"decision":"block"') }
Check "the 6th stop with no tool call in between is allowed (cap)" ((Run-Hook $wt $announce $null) -eq '')
Check "the cap resets after an allowed stop" ((Run-Hook $wt $announce $null) -match 'block')
# a tool call in the transcript since the last refusal resets the count: 4 more refusals, a tool call, then 5 more are refused
$trf = Join-Path $env:TEMP "sg-tr-$sid.jsonl"; Set-Content $trf '{"type":"user","message":"hi"}'; $script:tp = $trf
1..3 | ForEach-Object { Run-Hook $wt $announce $null | Out-Null }
Add-Content $trf '{"type":"assistant","message":{"content":[{"type":"tool_use","name":"Bash"}]}}'
Check "after a tool call the count restarts (refusal 1 again)" ((Run-Hook $wt $announce $null) -match 'block')
1..4 | ForEach-Object { Run-Hook $wt $announce $null | Out-Null }
Check "a text-only turn after that keeps counting: stop 6 since the tool call is allowed" ((Run-Hook $wt $announce $null) -eq '')
$script:tp = $null; Remove-Item $trf -ErrorAction SilentlyContinue
Check "a real block message is allowed" ((Run-Hook $wt "Blocked on the user's OK." $null) -eq '')
# hermetic: a sibling under TEMP, so the real RaylibGame/build/stop-all-work on this PC (the user's pause) cannot let it through
$sibTmp = ((Join-Path $env:TEMP "sgsib-$sid/RaylibGame-lod") -replace '\\','/')
Check "a sibling checkout (RaylibGame-lod) is guarded" ((Run-Hook $sibTmp $announce $null) -match 'block')
Run-Hook $sibTmp "Blocked." $null | Out-Null
Check "the user's own session (repo root) is not guarded" ((Run-Hook 'C:/x/RaylibGame' $announce $null) -eq '')
Check "RAYLIBGAME_STOP_GUARD=0 turns it off" ((Run-Hook $wt $announce '0') -eq '')
# (#2951) a fresh cw-wait file (tools/cw-wait.sh in the background) lets the session stop; a stale one does not
Check "a refusal says how to wait for code_worker jobs" ((Run-Hook $wt $announce $null) -match 'cw-wait\.sh')
$cw = Join-Path $env:TEMP "cw-wait-$sid.txt"; Set-Content $cw 'deadline 0 jobs x'
Check "a running cw-wait lets the stop through" ((Run-Hook $wt $announce $null) -eq '')
(Get-Item $cw).LastWriteTime = (Get-Date).AddMinutes(-10)
Check "a cw-wait file not touched for 10 minutes does not" ((Run-Hook $wt $announce $null) -match 'block')
Remove-Item $cw -ErrorAction SilentlyContinue
Remove-Item (Join-Path $env:TEMP "stop-guard-$sid.count") -ErrorAction SilentlyContinue

# --- the queue half (#2560)
. (Join-Path $PSScriptRoot 'stop-guard-queue.ps1')

# Get-ValidBlocks: a blocked line counts only while its reason can still be true
$live = { param($k, $id) @('2114', '46365979440') -contains $id }
$today = [datetime]'2026-11-30'
$bl = @(
    '#2506 waits on runner run 46365979440 (queued) (Water, 2026-11-30)',
    '#2205 not started, the restarted session takes it first (Water, 2026-11-30)',
    '#1703 blocked on PR #2114 (still open)',
    '#2362 fixed by PR #2383 (merged); waits on nothing',
    '#2291 PR parked by the user (2026-11-29)',
    '#2493 waiting for Lighting: their normal smoother',
    '#2040 waits on run 11111111111 (2026-11-26)',
    '#9 waits on the user (2026-11-20)')
$v = @(Get-ValidBlocks $bl $live $today)
Check "a live run keeps the block" ($v -contains '2506')
Check "'not started' with no dependency is not a block" ($v -notcontains '2205')
Check "an open dependency issue keeps the block" ($v -contains '1703')
Check "a merged dependency is not a block" ($v -notcontains '2362')
Check "waiting on the user keeps the block" ($v -contains '2291')
Check "waiting on a named session keeps the block" ($v -contains '2493')
Check "a finished run is not a block" ($v -notcontains '2040')
Check "a line older than 2 days is ignored" ($v -notcontains '9')
$q = "# queue`n#10 first`n#11 second (blocked: waits on the user)`n#12 third`n"
$open = { param($n) @('10', '12') -contains $n }
Check "the first open item is returned" ((Select-OpenQueueItem $q @() $open) -eq '#10 first')
Check "a (blocked line is skipped" ((Select-OpenQueueItem $q @() { param($n) $n -eq '11' }) -eq '')
Check "a session-blocked number is skipped" ((Select-OpenQueueItem $q @('10') $open) -eq '#12 third')
Check "closed items are skipped" ((Select-OpenQueueItem $q @() { param($n) $n -eq '12' }) -eq '#12 third')
Check "an empty queue gives nothing" ((Select-OpenQueueItem '' @() $open) -eq '')
Check "only the first N open-looking lines are looked up" ((Select-OpenQueueItem "#1 a`n#2 b`n#3 c" @() { param($n) $n -eq '3' } 2) -eq '')

$qwt = Join-Path $env:TEMP "sgq-$sid/.claude/worktrees/t"
New-Item -ItemType Directory -Force (Join-Path $qwt 'build'), (Join-Path $qwt 'docs/queues') | Out-Null
Set-Content (Join-Path $qwt 'build/session-area.txt') 'demo'
Set-Content (Join-Path $qwt 'docs/queues/demo.txt') "#10 open one`n#12 open two"
$env:RAYLIBGAME_STOP_GUARD_OPEN = '10,12'
Check "queue with an open item refuses a plain report" ((Run-Hook $qwt "Done. Tests pass." $null) -match 'open item: #10')
Check "the refusal names my_queue with the session's area" ((Run-Hook $qwt "Done. Tests pass." $null) -match 'my_queue\(area=\\?"demo')
Check "queue with an open item refuses 'Queue empty.'" ((Run-Hook $qwt "Queue empty." $null) -match '"decision":"block"')
$env:RAYLIBGAME_STOP_GUARD_LIVE = '46365979440'
Set-Content (Join-Path $qwt 'build/session-blocked.txt') "#10 waits on the user`n#12 waits on run 46365979440"
Check "every item declared blocked (user, live run) lets the stop through" ((Run-Hook $qwt "Done. Tests pass." $null) -eq '')
Set-Content (Join-Path $qwt 'build/session-blocked.txt') "#10 waits on the user`n#12 not started, past my context limit"
Check "a blocked line with no real reason does not count" ((Run-Hook $qwt "Done. Tests pass." $null) -match 'open item: #12')
$env:RAYLIBGAME_STOP_GUARD_LIVE = $null
Remove-Item (Join-Path $qwt 'build/session-blocked.txt')
Set-Content (Join-Path $qwt 'build/restart-requested') 'restart requested'
Check "a pending restart marker lets the stop through" ((Run-Hook $qwt "Done. Tests pass." $null) -eq '')
Remove-Item (Join-Path $qwt 'build/restart-requested')
Check "without the marker the open queue item refuses again" ((Run-Hook $qwt "Done. Tests pass." $null) -match 'open item: #10')
# (#2966) the user's global pause: <main checkout>/build/stop-all-work, found from a worktree or a sibling checkout
$main = Join-Path $env:TEMP "sgq-$sid"
New-Item -ItemType Directory -Force (Join-Path $main 'build'), (Join-Path $main 'RaylibGame/build') | Out-Null
Set-Content (Join-Path $main 'build/stop-all-work') 'paused'
Check "stop-all-work in the main checkout lets a worktree session stop (#2966)" ((Run-Hook $qwt $announce $null) -eq '')
Remove-Item (Join-Path $main 'build/stop-all-work')
Check "without stop-all-work the worktree session is refused again" ((Run-Hook $qwt "Done. Tests pass." $null) -match 'open item: #10')
$sib = Join-Path $main 'RaylibGame-lod'
Check "a sibling checkout is refused without stop-all-work" ((Run-Hook $sib $announce $null) -match 'block')
Set-Content (Join-Path $main 'RaylibGame/build/stop-all-work') 'paused'
Check "stop-all-work in RaylibGame lets a sibling checkout (RaylibGame-lod) stop" ((Run-Hook $sib $announce $null) -eq '')
Remove-Item (Join-Path $main 'RaylibGame/build/stop-all-work')
Remove-Item (Join-Path $env:TEMP "stop-guard-$sid.count") -ErrorAction SilentlyContinue
$env:RAYLIBGAME_STOP_GUARD_OPEN = '99'
Check "no open item in the queue lets a plain report through" ((Run-Hook $qwt "Done. Tests pass." $null) -eq '')
# (#2951) the SessionStart hook names the area and the next item
$sq = Join-Path $PSScriptRoot 'session-queue.ps1'
function Run-Start($cwd) { ((@{ session_id = $sid; cwd = $cwd; source = 'startup' } | ConvertTo-Json -Compress) | powershell -NoProfile -ExecutionPolicy Bypass -File $sq) -join '' }
Check "session start with no open item says the queue is empty" ((Run-Start $qwt) -match "area is 'demo'.*no open item")
$env:RAYLIBGAME_STOP_GUARD_OPEN = '12'
Check "session start names the next open item" ((Run-Start $qwt) -match 'next open item is #12 open two')
Check "session start outside a topic checkout prints nothing" ((Run-Start 'C:/x/RaylibGame') -eq '')
$env:RAYLIBGAME_STOP_GUARD_OPEN = $null
# (#2911) the area of a checkout several sessions share comes from the transcript's head
$map = Join-Path $env:TEMP "sgq-$sid/shared"
New-Item -ItemType Directory -Force (Join-Path $map 'docs/queues') | Out-Null
Set-Content (Join-Path $map 'docs/queues/areas.txt') "# map`nprompt:(?i)you are the UI/UX session | ui-ux"
$ttr = Join-Path $env:TEMP "sgq-$sid/ui.jsonl"; Set-Content $ttr '{"type":"user","message":"You are the UI/UX session."}'
$tru = Join-Path $env:TEMP "sgq-$sid/user.jsonl"; Set-Content $tru '{"type":"user","message":"fix the sky"}'
Check "a transcript that opens as UI/UX gets the ui-ux area" ((Get-SessionArea $map $ttr) -eq 'ui-ux')
Check "the user's own transcript in the same checkout gets no area" ((Get-SessionArea $map $tru) -eq '')
Check "no transcript gives no area" ((Get-SessionArea $map) -eq '')
Remove-Item (Join-Path $env:TEMP "sgq-$sid") -Recurse -Force -ErrorAction SilentlyContinue
Remove-Item (Join-Path $env:TEMP "stop-guard-$sid.count") -ErrorAction SilentlyContinue
exit $fail
