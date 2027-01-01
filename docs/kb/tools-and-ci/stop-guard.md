---
id: tools-and-ci.stop-guard
title: The stop guard hook - when a session may end its turn
kind: subsystem
area: tools-and-ci
topics: [hooks, stop-guard, queues, Stop]
sources: [.claude/hooks/stop-guard.ps1, .claude/hooks/stop-guard-classify.ps1:Test-StopAnnounce, .claude/hooks/stop-guard-queue.ps1:Select-OpenQueueItem, .claude/hooks/stop-guard-queue.ps1:Get-ValidBlocks, .claude/hooks/stop-guard-queue.ps1:Get-SessionArea, docs/queues/README.md, "#2466", "#2560", "#2951", "#2966"]
paths: [.claude/hooks/stop-guard.ps1, .claude/hooks/stop-guard-classify.ps1, .claude/hooks/stop-guard-queue.ps1, docs/queues/areas.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-28 701cb44bc coordinator-24
status: reviewed
---
`.claude/hooks/stop-guard.ps1` is the Stop hook. It applies only to topic sessions: a folder under
`.claude/worktrees/` or named `RaylibGame-<name>` (the user's own session in the root `RaylibGame` folder stops
freely). It answers a stop with a JSON block decision and a reason, so
the session continues, in two cases:

1. **The last message announces work instead of doing it** ("Next: X", "waiting for your go"):
   `stop-guard-classify.ps1:Test-StopAnnounce` matches phrase lists (any "I'll <verb>" counts; quoted text and code
   spans are dropped first). A message that says the queue is done or blocked passes. One wait passes (#2911): a lead
   session that says it waits for a woken session's done-message to resume it, because that message does arrive.
2. **The session's queue still has an open item** (#2951), whatever the message says ("Queue empty." included). The area comes from `build/session-area.txt`, else from
   `docs/queues/areas.txt` of the session's checkout (`<regex on the folder> | <area>`, or `prompt:<regex> | <area>`
   matched on the start of the transcript); the queue is `docs/queues/<area>.txt` as it is on
   `origin/staging`. `Select-OpenQueueItem` returns the first item whose issue is still open (closed or labelled
   `fixed in open PR` counts as done; at most 4 lookups), skipping lines marked `(blocked` and items in
   `build/session-blocked.txt` that `Get-ValidBlocks` accepts: its last date at most 2 days old (an undated line is not aged), and naming what it waits on (the user, a session
   name with "waiting" or "blocked", another open issue, or a run id).

**A stop is always allowed when** (tested in this order)**:** `CLAUDE_LOCAL=1`; `RAYLIBGAME_STOP_GUARD=0`; the file `build/stop-all-work` exists
in the main checkout (#2966); `build/restart-requested` exists in the session's checkout (#2560); or
`%TEMP%\cw-wait-<session id>.txt` is under 3 minutes old (`tools/cw-wait.sh` is waiting on code_worker jobs).

**Cap:** after 5 refusals in a row with no tool call between them the stop is allowed (the count is in
`%TEMP%\stop-guard-<session id>.count` and resets after 30 min or any tool use). The file's header comment says 3 and is stale;
the code's `$cap` is 5.

Log: `%TEMP%\stop-guard.log`, one line per decision. Tests: `.claude/hooks/stop-guard.tests.ps1` (by hand; no CI job).

To stop legitimately: finish or take the next item, or write the block to `build/session-blocked.txt` with what it
waits on, and say "every item done or blocked" with which and on what.

Do not: set `RAYLIBGAME_STOP_GUARD=0` yourself or create `stop-all-work` (the user's switch); reword a message to slip
past the phrase list.
