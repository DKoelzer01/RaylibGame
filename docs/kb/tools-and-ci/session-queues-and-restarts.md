---
id: tools-and-ci.session-queues-and-restarts
title: Session queues, handoffs and restarts
kind: subsystem
area: tools-and-ci
topics: [coordination, queues, restarts, handoff]
sources: [docs/queues/README.md, docs/queues/areas.txt, tools/coord/cycle_session.sh, .claude/hooks/compact-handoff.ps1, .claude/hooks/stop-guard-queue.ps1, CLAUDE.md#Sessions and coordination, "#1897", "#2466", "#2469", "#2560"]
paths: [docs/queues/README.md, docs/queues/areas.txt, tools/coord/cycle_session.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
**Queues (#2466).** `docs/queues/<area>.txt` holds one `#N` per line, first is next; text after the number is a note.
Areas: tools-and-ci, lighting, water, ui-ux, progression, space, art, terrain. The coordinator grooms them; a session
asks the MCP `my_queue(area)` for its next open items. `docs/queues/areas.txt` maps a checkout folder to an area
(`<regex> | <area>`). The stop guard reads the queue from `origin/staging` (`tools-and-ci.stop-guard`): a stale first
line ends a session early or keeps it going on finished work.

**Blocked items.** An item a session cannot take goes into `build/session-blocked.txt` as `#N reason`, with a comment
on the issue. The reason must name what it waits on.

**Handoff.** `build/session-handoff.md` (done, PRs, next, blocked; `build/session-handoff-<slug>.md` when two
sessions share a folder) is what a restarted or compacted session reads;
`compact-handoff.ps1` prints it after a compaction. Anything that should outlive the worktree is also copied to
`Z:\claude-media\notes\<area>\`.

**Restarts (`tools/coord/cycle_session.sh`, #1897).**
- `status`, `check <name>`: context size against the threshold (`CYCLE_THRESHOLD`, default 180,000 tokens).
- `request <name>`: writes `build/restart-requested` in that session's checkout, so its stop guard lets the turn end
  (#2560).
- `self`: a topic session restarts itself, detached; needs a handoff written in the last 60 minutes; the session then
  ends its turn with no further tool call.
- `restart <id|name> [--when-idle <minutes>] [--dry] [--cwd] [--handoff] [--model]`: the coordinator's form. With
  `--when-idle` it writes the same marker and waits for two idle reads.
Sessions start with auto-compaction at `CYCLE_AUTOCOMPACT` (default 300,000 tokens). The script never runs
`claude rm` on a session whose folder is a `.claude/worktrees/` worktree (rm deletes a clean worktree under the
restarted session).

Tests: `tools/coord/cycle_session.tests.sh` (by hand).

Do not: end a turn on "Next: X"; restart mid-task; leave the handoff older than the work; write a queue file from a
feature session (the coordinator's file; propose the line).
