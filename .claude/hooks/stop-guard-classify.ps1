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
    '(?i)\bonce (it|the run|that) (finishes|completes|is done)\b'
)

function Test-StopAnnounce([string]$text) {
    if (-not $text) { return '' }
    # Quoted words are not announcements (a report quoting the hook's own phrases): drop code blocks, code spans and "quotes".
    $text = $text -replace '(?s)```.*?```', ' ' -replace '`[^`\r\n]*`', ' ' -replace '"[^"\r\n]*"', ' ' -replace '“[^”\r\n]*”', ' '
    foreach ($p in $script:StopAnnouncing) {
        if ($text -match $p) {
            $hit = $Matches[0].Trim()
            foreach ($a in $script:StopQueueDone) { if ($text -match "(?i)$a") { return '' } }
            return $hit
        }
    }
    return ''
}
