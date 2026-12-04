---
id: tools-and-ci.switch-guard-off-switches
title: The off switches of the guards - CLAUDE_LOCAL, RAYLIBGAME_STOP_GUARD, RAYLIBGAME_LOOKUP_GATE, stop-all-work
kind: switch
area: tools-and-ci
topics: [hooks, env, guards, local-mode]
sources: [.claude/hooks/machine-guard.ps1, .claude/hooks/stop-guard.ps1, .claude/hooks/lookup-hint.ps1, CLAUDE.md, "#2929", "#2966", "#2266"]
paths: [.claude/hooks/machine-guard.ps1, .claude/hooks/stop-guard.ps1, .claude/hooks/lookup-hint.ps1]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
All are the **user's** switches. Default: unset or absent, guards on.

| Switch | Read by | Effect |
|---|---|---|
| `CLAUDE_LOCAL=1` | machine guard, stop guard, the user-level runner | local-model session (#2929): no slot check, no stop guard |
| `RAYLIBGAME_STOP_GUARD=0` | stop guard | every stop allowed for that session |
| file `build/stop-all-work` in the main checkout | stop guard | every stop allowed for every topic session (#2966) |
| `RAYLIBGAME_LOOKUP_GATE=0` | lookup gate | shell and Grep searches of source allowed |
| `SLOT_PARALLEL=1` inside the command | machine guard | a second run beside the first (host plus client); the slot is still needed |

`SLOT_PARALLEL=1` is the only one a session uses itself. `RAYLIBGAME_HOOK_RUNNER` is internal (set by the
user-level runner); never set it by hand.

The session waker that also read `build/stop-all-work` was removed (#2994); the file stays.
