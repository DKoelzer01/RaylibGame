---
id: tools-and-ci.hooks-user-level-runner
title: The user-level hook runner - staging's hooks for every checkout
kind: subsystem
area: tools-and-ci
topics: [hooks, user-level, install, staging]
sources: [.claude/settings.json, tools/hooks/install-user-hooks.ps1, tools/hooks/run-current.ps1, .claude/hooks/machine-guard.ps1, .claude/hooks/stop-guard.ps1, "#2951"]
paths: [tools/hooks/install-user-hooks.ps1, tools/hooks/run-current.ps1]
confidence: code-verified
supersedes: [tools-and-ci.gotcha-hooks-run-from-own-checkout]
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
**Gotcha: hooks run from the session's own checkout.** `.claude/settings.json` resolves each hook under
`$CLAUDE_PROJECT_DIR` or the git top level: the session's worktree, on whatever commit its branch was cut from. So a
merged hook fix can still show the old behaviour in a session. #2951 (stop guard lets sessions idle) added a second
route for the hooks where that mattered.

`tools/hooks/install-user-hooks.ps1` copies `tools/hooks/run-current.ps1` to `~/.claude/hooks/rg-run-current.ps1` and
registers it in the user's `~/.claude/settings.json` for:
- Stop: `stop-guard`;
- PreToolUse (Bash|PowerShell): `machine-guard`;
- PreToolUse (Bash|PowerShell|Grep): `lookup-hint`;
- PreToolUse (Edit|Write|MultiEdit|NotebookEdit): `edit-guard`;
- SubagentStart: `claude-md-fresh`;
- SessionStart (startup|resume|clear): `session-queue`;
- PostToolUse and PostToolUseFailure on the deweyserver `code_*` lookup tools: `lookup-hint` (telemetry).
`-Uninstall` removes both; the installer backs up the settings file first.
Setup: run `tools/hooks/install-user-hooks.ps1` once per machine.

The runner acts only when the session's folder path starts with `%USERPROFILE%\RaylibGame` (`RAYLIBGAME_ROOT`
overrides the root), and passes at once for `CLAUDE_LOCAL=1`. It exports the hook files of the **main checkout's**
`origin/staging` (`git archive` of `.claude/hooks` and `tools/slot.sh`) into
`%LOCALAPPDATA%\raylibgame-hooks\<first 12 hex of the tree id>\`; if that fails it runs the checkout's own hook. It reuses the folder until staging's tree changes, deletes folders older
than 7 days, sets `RAYLIBGAME_HOOK_RUNNER=1` and runs the named hook with the same input.

The project copies of `stop-guard.ps1`, `machine-guard.ps1`, `claude-md-fresh.ps1`, `edit-guard.ps1` and `lookup-hint.ps1`
stand down when the runner file exists and `RAYLIBGAME_HOOK_RUNNER` is not set, so a hook does not run twice.

Consequences:
- A fix to a hook the runner registers takes effect for every session once it is merged to staging and the **main checkout**
  has fetched it (the runner reads the main checkout's `origin/staging` ref; worktrees share that ref); no restart or
  merge into each branch is needed.
- The hooks the installer does not register (the build check, `compact-handoff.ps1`, `lookups-first.ps1`) still run from
  the checkout; the old hand copy of the lookup gate (`~/.claude/hooks/rg-lookup-gate.ps1`) and its settings entries
  are meant to be deleted (#3584, installer header).
- When a hook misbehaves, first find which copy ran: the branch's file, or the export under
  the `raylibgame-hooks` folder in `%LOCALAPPDATA%`.
- Testing a hook change before it merges: run its `.tests.ps1` file; the live hook is staging's.

Do not: run the installer or edit `~/.claude/settings.json` without the user's yes (it is the user's configuration);
assume a hook change is live because your branch has it.
