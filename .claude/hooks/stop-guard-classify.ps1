# Classifier for the Stop hook (#2466): does a turn's last message end on announced-but-undone work?
# Test-StopAnnounce returns the matched phrase, or '' when the turn may end (a real block, a finished queue, a report).
# Tests: stop-guard.tests.ps1.

# A real block or a finished queue: the turn may end.
$script:StopAllowed = @(
    'every item (in my queue )?(is |are )?(done|blocked)',
    'queue (is )?(empty|done)',
    'nothing (left|queued|ready)',
    '\bblocked (on|by)\b',
    '\bneeds? your (direct )?(ok|decision|answer)',
    'restart(ing)? (me|this session)',
    'handoff (file )?(is )?(written|current)',
    'playtest (hold|in progress)'
)
# The turn names work it has not done.
$script:StopAnnouncing = @(
    '(?im)^\W*next\b[^.\r\n]{0,12}:',
    '(?i)\b(next up|up next)\b',
    '(?i)\b(i.ll|i will|i.m going to|going to|let me) (now )?(start|begin|continue|move on|work on|take|build|fix|write|do|look|check|dispatch|watch|wait)',
    '(?i)\bnext,? i.ll\b',
    '(?i)\b(then|after that|afterwards),? i.ll\b'
)

function Test-StopAnnounce([string]$text) {
    if (-not $text) { return '' }
    foreach ($a in $script:StopAllowed) { if ($text -match "(?i)$a") { return '' } }
    foreach ($p in $script:StopAnnouncing) { if ($text -match $p) { return $Matches[0].Trim() } }
    return ''
}
