---
id: tools-and-ci.machine-guard
title: The machine guard hook - which commands count as a run or a build
kind: subsystem
area: tools-and-ci
topics: [hooks, slot, machine-guard, PreToolUse]
sources: [.claude/hooks/machine-guard.ps1, .claude/hooks/machine-guard-classify.ps1:Get-MachineGuardKind, .claude/hooks/machine-guard-classify.ps1:Select-MgBusyRuns, .claude/hooks/machine-guard.tests.ps1, .claude/settings.json, "#1477", "#1864", "#1919", "#2862", "#2929"]
paths: [.claude/hooks/machine-guard.ps1, .claude/hooks/machine-guard-classify.ps1, .claude/settings.json]
confidence: code-verified
supersedes: [tools-and-ci.gotcha-exited-processes-read-as-running]
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
`.claude/hooks/machine-guard.ps1` is the PreToolUse hook for Bash and PowerShell commands. It classifies the command
with `machine-guard-classify.ps1:Get-MachineGuardKind` and refuses (exit 2, with the reason) in three cases.

**Classification**
- `run`: a command segment whose command word is `game`, `game.exe`, `game_tests` (or a path to one), or `ctest`.
- `build`: `cmake --build`; a compiler, make or ninja as the command word; or a segment that starts with an
  executable under `build/`.
- A wrapper script that starts the game (`tools/regression.sh`, `tools/test_join.sh`) is not classified as a run
  (inferred from the patterns, not tested): the slot rule still applies to it.
- nothing: everything else. Text that is only a message is dropped before matching: heredoc bodies, the values of
  `--body`, `-m` and similar, and the quoted command of `ssh` or `tools/sandbox.sh` (that does not run on this PC). Inert
  command words (`gh`, `git`, `grep` and others) never count.

**Refusals**
1. A run without the slot: the session must hold it (`tools/slot.sh holds`, or the lock's session id is this
   session's, or the command works in the holder's worktree).
2. A run while another run of this session is still going: one at a time, subagents included. A command that
   contains `SLOT_PARALLEL=1` is let through (host plus client tests). `Select-MgBusyRuns` ignores processes that
   have exited and the user's own playtest `game.exe` in the main checkout.
3. A build during someone else's quiet window (`tools/slot.sh quiet-other`). A quiet hold that is this session's (its subagent working in another worktree, #4154) does not count: `Test-HoldIsThisSession` decides, as for runs.

**Let through:** a session with `CLAUDE_LOCAL=1` (local mode, #2929). The hook fails open: if it cannot parse its
input or find `slot.sh`, the command runs.

**Two copies.** When the user-level runner `~/.claude/hooks/rg-run-current.ps1` exists, the project copy stands down
and the runner runs staging's current guard instead (`tools-and-ci.hooks-user-level-runner`). The project-settings
PreToolUse entry for Bash and PowerShell is removed (#3742); where the installer has run, the guard runs only
through the runner.

**Gotcha (#2862): exited processes read as running.** The process query still returns a `game.exe` that has exited
while a parent shell or a waiting script holds a handle to it; the guard once refused with "another run is going" when
none was. In any "is it still running" test in PowerShell, check `HasExited` (or a missing exit time), not only that
an entry exists. The guard also false-positives on message text now and then (2026-11-26, `docs/notes/incidents.md`;
again 2026-12-04: a PowerShell call that only passed command strings naming the game binary to the classifier
function was refused as a run): report it, do not hide the command in a script.

Tests: `.claude/hooks/machine-guard.tests.ps1` (PowerShell; cases for the classifier and the busy-run filter); no CI
job runs it.

Changing it: the classifier is a pure function, so add a test case first. Hooks change only with the user's OK.

Do not: wrap a game run in a script to hide it from the guard, or ask another session to run it (CLAUDE.md: never
route around a refusal); read a refusal as a bug before `tools/slot.sh status`.
