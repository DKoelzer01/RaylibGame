# Classifier for the Stop hook (#2466): does a turn's last message end on announced-but-undone work?
# Test-StopAnnounce returns the matched phrase, or '' when the turn may end.
# An announcement wins over a "blocked" mention ("X is blocked. Next: I'll start Y." must not stop); only a finished queue
# ("every item is done or blocked", "queue empty") lets a message that also names more work end the turn.
# Tests: stop-guard.tests.ps1.

$script:StopQueueDone = @(
    'every item (in (my|the) queue )?(is |are )?(done|blocked)',
    'queue (is )?(empty|done)',
    'nothing (left|queued|ready) (to do|in my queue)'
)
$script:StopAnnouncing = @(
    '(?im)^\W*next\b[^.\r\n]{0,12}:',
    '(?i)\b(next up|up next)\b',
    '(?i)\b(i.ll|i will|i.m going to|going to|let me) (now )?(start|begin|continue|carry on|move on|work on|take|build|fix|write|do|look|check|dispatch|watch|wait|bring|post|send|report|pick)',
    '(?i)\b(i.m|i am) (now )?(continuing|carrying on|starting|moving on|working on)\b',
    '(?i)\bcontinuing with\b',
    '(?i)\bcarry on\b',
    '(?i)\bnext,? i.ll\b',
    '(?i)\b(then|after that|afterwards),? i.ll\b',
    '(?i)\bonce (it|the run|that) (finishes|completes|is done)\b',
    # (#2911) phrasings that ended UI/UX's turns on pending work
    '(?im)^\W*(remaining|still to do|to do|plan)\b[^.\r\n]{0,12}:',
    '(?i)\bthe next step\b',
    # (#2951) not after was/were/is/are/been: "UI/UX was waiting on two jobs" describes another session (a false refusal)
    '(?i)(?<!\b(was|were|is|are|been)\s+)\b(pausing|paused|waiting|holding|standing by)\s+(until|for|on)\b',
    '(?im)^\W*now (doing|working on|running|starting)\b',
    '(?i)\b(i.ll|i will)\s+(?!not\b|never\b)[a-z]+'   # any verb: the list above misses wake, ask, rerun, review, merge, push, open...
)
# A lead session paused for a woken session waits on a message that does arrive (a cross-session message resumes an idle
# session, #2911): saying so is the one wait that may end the turn.
$script:StopWaitOk = '(?i)\b(woken session|its done-message|done-message)\b[^.\r\n]*\b(resum|wake)'

function Test-StopAnnounce([string]$text) {
    if (-not $text) { return '' }
    # Quoted words are not announcements (a report quoting the hook's own phrases): drop code blocks, code spans and "quotes".
    # ...except a message that is itself one quoted announcement (the whole line in quotes, #2911).
    if ($text -match '(?im)^\W{0,3}["“`]\s*(next\b[^.\r\n]{0,12}:|i.ll\s|i will\s)') { return $Matches[0].Trim() }
    $text = $text -replace '(?s)```.*?```', ' ' -replace '`[^`\r\n]*`', ' ' -replace '"[^"\r\n]*"', ' ' -replace '“[^”\r\n]*”', ' '
    if ($text -match $script:StopWaitOk) { return '' }
    foreach ($p in $script:StopAnnouncing) {
        if ($text -match $p) {
            $hit = $Matches[0].Trim()
            foreach ($a in $script:StopQueueDone) { if ($text -match "(?i)$a") { return '' } }
            return $hit
        }
    }
    return ''
}
