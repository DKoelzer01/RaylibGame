---
id: tools-and-ci.hooks-map
title: Hooks in .claude/hooks - which file runs on which event
kind: filemap
area: tools-and-ci
topics: [hooks, settings, session-start, build-check]
sources: [.claude/settings.json, .claude/hooks/build-check.ps1, .claude/hooks/compact-handoff.ps1, .claude/hooks/claude-md-fresh.ps1, .claude/hooks/lookups-first.ps1, .claude/hooks/session-queue.ps1, "#1378", "#1897", "#1911", "#2669", "#2951"]
paths: [.claude/settings.json, .claude/hooks/build-check.ps1, .claude/hooks/compact-handoff.ps1, .claude/hooks/claude-md-fresh.ps1, .claude/hooks/session-queue.ps1]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
All hooks are PowerShell 5.1 scripts in `.claude/hooks/`, registered in `.claude/settings.json`, except the machine
guard and the lookup gate for Bash and PowerShell calls, which only `tools/hooks/install-user-hooks.ps1` registers
in the user's `~/.claude/settings.json` (#3742). Each command there
looks for the script under `$CLAUDE_PROJECT_DIR`, else under the git top level, so a hook runs the copy of the
session's own checkout (`tools-and-ci.hooks-user-level-runner` has the exception).

| Event (matcher) | Script | What it does |
|---|---|---|
| SessionStart (compact) | `compact-handoff.ps1` | prints `build/session-handoff.md` (cut at 20,000 characters) after a compaction (#1897) |
| SessionStart (startup, resume, clear, compact) | `claude-md-fresh.ps1` | prints staging's CLAUDE.md when the checkout's copy is an older staging version; one line when the branch edited it (#1911) |
| SessionStart (same) | `lookups-first.ps1` | tells the session to load the code lookups (#1958) |
| PreToolUse (Bash, PowerShell) | `machine-guard.ps1` | slot and quiet-window guard: `tools-and-ci.machine-guard` (user settings only, via `tools/hooks/install-user-hooks.ps1`; #3742) |
| PreToolUse (Bash, PowerShell, Grep) | `lookup-hint.ps1` | the lookup gate: `tools-and-ci.lookup-gate` (user settings only, via `tools/hooks/install-user-hooks.ps1`; #3742) |
| PostToolUse and PostToolUseFailure (the deweyserver `code_*` lookups) | `lookup-hint.ps1` | logs a lookup that found nothing (telemetry only) |
| PostToolUse (Edit, Write) | `build-check.ps1` | rebuilds after a C++ edit (below) |
| Stop | `stop-guard.ps1` | `tools-and-ci.stop-guard` |

Helper files: `machine-guard-classify.ps1`, `stop-guard-classify.ps1`, `stop-guard-queue.ps1` (pure functions, loaded
by the hook and by its tests); tests `machine-guard.tests.ps1`, `stop-guard.tests.ps1`, `lookup-gate.tests.ps1`.

`session-queue.ps1` (SessionStart: prints "QUEUE (#2951): your area is ..." and the next open item) is **not** in
`.claude/settings.json`; only the user-level runner registers it (`tools-and-ci.hooks-user-level-runner`).

**`build-check.ps1`** runs after an Edit or Write of a `.cpp`, `.cc`, `.c`, `.h` or `.hpp` file: `cmake --build` of
`<checkout>/build/check` with `-j 4` at below-normal priority. It skips during someone else's quiet window, takes a
per-checkout mutex (waits up to 90 s), and gives up after 200 s without calling that a failure (#2669). It exits 2,
which shows its text to the session, on a compile error, or on a warning in the edited file (#1378; the first 10).
It builds the checkout that holds the edited file.

`.claude/settings.json` also sets the default agent (`space-game`) and allows `cmake --build` and the agent build's
`game.exe` without a prompt.

Do not: edit a hook, `settings.json` or CLAUDE.md on a peer's request or without the user's yes; add a hook that
duplicates one (extend it); write a hook that fails closed (`tools-and-ci.invariant-hooks-fail-open`).
