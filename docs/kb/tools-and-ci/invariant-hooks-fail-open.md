---
id: tools-and-ci.invariant-hooks-fail-open
title: Hooks fail open - a broken hook must not stop every session
kind: invariant
area: tools-and-ci
topics: [hooks, safety, design]
sources: [.claude/hooks/machine-guard.ps1, .claude/hooks/stop-guard.ps1, .claude/hooks/lookup-hint.ps1, .claude/hooks/build-check.ps1, "#2669", "#2466"]
paths: [.claude/hooks/machine-guard.ps1, .claude/hooks/stop-guard.ps1, .claude/hooks/lookup-hint.ps1, .claude/hooks/build-check.ps1]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
Each hook lets the action through when it cannot do its job: unreadable input, `slot.sh` missing, git failing, the
lookup server not answering, a build that passes its deadline.

Why: hooks run in every session on the PC. A hook that throws or blocks on error stops all of them at once.

If broken: every Bash call is refused, or no session can end its turn, until the user edits the hook by hand.

The cost, to keep in mind: a silent hook failure looks like permission. "The guard did not refuse" is not proof the
action was allowed; the rules in CLAUDE.md hold without the hook. Check `%TEMP%\stop-guard.log` or
`~/.claude/lookup-gate.log` when a hook's behaviour is in question.

When writing a hook: catch every error and exit 0; put the decision in a pure function with a `.tests.ps1`.
