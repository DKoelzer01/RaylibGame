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
    "#2414 is blocked on your OK. Next: I'll start #2434."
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
    ""
)
foreach ($t in $refuse) { Check "refuses: $($t.Split("`n")[-1])" ((Test-StopAnnounce $t) -ne '') }
foreach ($t in $allow)  { Check "allows: $($t.Split("`n")[0])" ((Test-StopAnnounce $t) -eq '') }

# --- the hook end to end (refusal, cap, scope)
$hook = Join-Path $PSScriptRoot 'stop-guard.ps1'
$sid = 'test' + [guid]::NewGuid().ToString('N').Substring(0, 8)
$wt = 'C:/x/.claude/worktrees/t'
function Run-Hook($cwd, $msg, $env0) {
    $json = @{ session_id = $sid; cwd = $cwd; last_assistant_message = $msg } | ConvertTo-Json -Compress
    $env:RAYLIBGAME_STOP_GUARD = $env0
    $out = $json | powershell -NoProfile -ExecutionPolicy Bypass -File $hook
    $env:RAYLIBGAME_STOP_GUARD = $null
    return ($out -join '')
}
$announce = "Done.`nNext: #2434."
1..3 | ForEach-Object { Check "refusal $_ of 3" ((Run-Hook $wt $announce $null) -match '"decision":"block"') }
Check "the 4th stop is allowed (cap)" ((Run-Hook $wt $announce $null) -eq '')
Check "the cap resets after an allowed stop" ((Run-Hook $wt $announce $null) -match 'block')
Check "a real block message is allowed" ((Run-Hook $wt "Blocked on the user's OK." $null) -eq '')
Check "a sibling checkout (RaylibGame-lod) is guarded" ((Run-Hook 'C:/Users/dewey/RaylibGame-lod' $announce $null) -match 'block')
Run-Hook 'C:/Users/dewey/RaylibGame-lod' "Blocked." $null | Out-Null
Check "the user's own session (repo root) is not guarded" ((Run-Hook 'C:/x/RaylibGame' $announce $null) -eq '')
Check "RAYLIBGAME_STOP_GUARD=0 turns it off" ((Run-Hook $wt $announce '0') -eq '')
Remove-Item (Join-Path $env:TEMP "stop-guard-$sid.count") -ErrorAction SilentlyContinue
exit $fail
