# Delegate protocol (#2990, part of #2986)

How a coordinating Claude session hands a task to a **delegate** (a local-model session, e.g. Qwen4, that refines the
spec and runs code_worker batches) and what the delegate hands back. Both sides are plain Markdown with the headings
below, so a script can check them and a person can read them.

## 1. The envelope (coordinator -> delegate)

```
# Task: <one line>
issue: #N (<title>)            area: <kb area>           base: staging
budget: <max code_worker jobs>, <max wall time>        reviewer: <session that reads every diff>
## Goal
What must be true when the task is done, in the user's terms. One behaviour per task.
## Known
Facts the coordinator already has: the cause if known, the files and functions (path:symbol), values to keep,
the test that must pass. Card ids to read first (kb_get).
## Constraints
What not to touch; protocol/save rules; user decisions that apply (decisions.md date).
## Escalate when
Conditions that stop the delegate and come back: a decision only the user can make, a change outside the listed
files, a test that cannot be written, two failed jobs on one chunk, any doubt about a card marked session-claim.
```

## 2. What the delegate does
1. Read the cards: `kb_for_paths(files)` (read_first first), `kb_search` for the task, `kb_get` each one that applies.
2. Look the code up (code_find, code_body, code_refs); never guess a name or value.
3. Write the chunks (tools/llm-bench/worker-rules.md section 3), run `spec_lint` on each, fix what it finds.
4. Queue the batch (code_worker), read every diff, rerun a chunk with a sharper spec rather than accept a wrong diff.
5. Propose every fact it learned that the cards lacked or got wrong (`kb_propose`), before reporting.

## 3. The report (delegate -> coordinator)

```
# Report: <task line>
status: done | partial | blocked | escalated
## Done
What changed, branch or job ids, the tests that now pass (names), evidence.
## Jobs
<job id> <chunk> <status> <spec_lint verdict> <diff read: yes/no, ok/sent back>
## Not done / blocked
What and why; what would unblock it.
## Escalations
Questions only the coordinator or user can answer, each with the delegate's recommendation.
## New facts learned            (required; "none" is an answer)
- <fact> -> kb_propose #<proposal id> (or: corrects <card id>)
## Cards that misled me
- <card id>: what was wrong (also proposed as a correction)
```

A report without "New facts learned" is incomplete. The coordinator reviews the proposals (`kb_proposals`) and closes
each one (`kb_proposal_close`); accepted ones become cards in the next docs/kb PR.

## 4. Who may do what
Delegates run as the read-only local identities (deweyserver MCP `READONLY_TOOLS`): every lookup, `spec_lint`, the
`kb_*` reads and `kb_propose`. code_worker is not open to them yet: until a delegate allowlist exists, the delegate
returns its checked specs and the coordinator queues the batch (step 4 then is the coordinator's). They do not push, merge, label PRs, close proposals or post outside the
task. Anything else is an escalation.
