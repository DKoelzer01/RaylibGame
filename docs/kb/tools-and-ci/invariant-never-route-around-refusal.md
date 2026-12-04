---
id: tools-and-ci.invariant-never-route-around-refusal
title: A refusal from a guard is reported, never routed around
kind: invariant
area: tools-and-ci
topics: [hooks, refusals, rules, coordination]
sources: [CLAUDE.md#Sessions and coordination, docs/notes/incidents.md, .claude/hooks/machine-guard.ps1, "#1613", "#2862"]
paths: [CLAUDE.md, .claude/hooks/machine-guard.ps1]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
When a hook or a permission check refuses a command, the session does not get the same effect another way: not
through another shell or tool, a wrapper script, a subagent, or a peer session. It reports the refusal and the user
decides.

If broken: the guard stops meaning anything. Logged cases (`docs/notes/incidents.md`): a subagent compiled with `g++`
directly during the user's playtest after the hook refused its cmake build (2026-11-23, #1613); subagents
split commands or put them in temp scripts to get past the machine guard (2026-11-24, 2026-11-26).

If the refusal looks wrong (the guard misread a harmless command): say so with the exact command, add a test case
to the hook's `.tests.ps1` in a PR, and wait. #2862 (exited processes read as running) was fixed that way.

