---
id: tools-and-ci.overview
title: Tools and CI on one page - hosted CI, the runner, the merge bot, hooks, the machine slot
kind: overview
area: tools-and-ci
topics: [ci, runner, hooks, mergebot, slot, coordination]
sources: [.github/CI.md, .github/workflows/pr-checks.yml, .github/workflows/selfhosted.yml, tools/ci/ci_plan.sh, tools/mergebot/mergebot.py, .claude/settings.json, tools/slot.sh, "#1016", "#1477", "#1744"]
paths: [.github/CI.md, .github/workflows/pr-checks.yml, .github/workflows/selfhosted.yml, .claude/settings.json, tools/slot.sh, tools/mergebot/mergebot.py]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
This area is shell, PowerShell, YAML and one Python bot; none of it is in `game.exe`. Scripts carry their own usage in
the header comment: read the header before you describe or change one.

**Where checks run (`.github/CI.md`).**
- **Hosted CI** (`.github/workflows/pr-checks.yml`, GitHub's runners, every PR): static checks, the Linux
  build, `game_tests`, 8 null-GL scenario shards; the Windows build runs on PRs only for paths in
  `tools/ci/windows_paths.sh`, plus pushes and the nightly; the one required check is `CI ok`. See `tools-and-ci.hosted-ci`,
  `tools-and-ci.static-checks`, `tools-and-ci.nogl-shards`.
- **The runner** (`.github/workflows/selfhosted.yml`, GPU containers on deweyserver; never a `pull_request` trigger):
  the GPU bit-exact check, headless scenarios, server and join tests, the headless regression. A `plan` job picks a
  tier. See `tools-and-ci.selfhosted-workflow`, `tools-and-ci.ci-tiers`, `tools-and-ci.runner-slots-and-locks`.
- **The user's PC**: rendering, timing, captures, the local regression half; guarded by the machine slot.

**Judging a run.** Failures are marked known or NEW against `tools/ci/known_failures.txt` plus the quarantine lines
of `tools/ci/nightly_scenarios.txt`; only NEW is red. See `tools-and-ci.failure-marking`,
`tools-and-ci.known-failures-and-quarantine`.

**Merging.** `tools/mergebot/mergebot.py` (deployed on deweyserver as `mergebot`) turns the `ready` label into
auto-merge and, as the merge train, tests each batch of merges with one runner run. See `tools-and-ci.merge-bot`,
`tools-and-ci.merge-train`.

**On the PC, per session.**
- Hooks in `.claude/hooks/`: `.claude/settings.json` registers the stop guard, build check, edit guard, the Read
  entry, the SessionStart notes and the PostToolUse telemetry, while the machine guard and lookup gate for Bash
  and PowerShell calls are registered only in the user settings by `tools/hooks/install-user-hooks.ps1` (#3742).
  See `tools-and-ci.hooks-map`.
- `tools/slot.sh`: one session runs the game at a time. See `tools-and-ci.machine-slot`.
- `tools/quiet.sh`, `tools/testrun.sh`, `tools/summarize_log.sh`: output kept out of context
  (`tools-and-ci.quiet-and-testrun`). `tools/sandbox.sh`: build and run on deweyserver (`tools-and-ci.sandbox`).
  `tools/ci/prereview.sh`: the check before `ready` (`tools-and-ci.prereview`).
- `tools/coord/`: the coordinator's scripts (restarts, disk sweep, PR sweep, alerts). See `tools-and-ci.coord-map`.

**Data files a spec may need to edit** (all in `tools/ci/`): `known_failures.txt`, `nightly_scenarios.txt`,
`scenario_map.txt`, `scenario_owners.txt`, `nogl_exclude.txt`, `protocol_reservations.txt`, `perf_budgets.txt`,
`asset_budgets.txt`, `sim_integer_files.txt`, `render_origin_baseline.txt`. See `tools-and-ci.ci-files-map`.

**The editor** (`editor.exe`, #2455) is a design document only; no code exists. See `tools-and-ci.editor`.

**Not here:** deweyserver itself, the MCP, code_worker and the local models are the infrastructure area
(`infrastructure.overview`, `infrastructure.mcp-deploy`, `infrastructure.spec-lint`). The scenario harness
(`src/space/scenario.cpp`) belongs to ui-ux; this area owns how CI calls it (`tools-and-ci.contract-scenario-harness`).

**Traps for a spec writer.**
- `.sh` files are LF, everything else CRLF; scripts must run under Git's bash, not busybox
  (`tools-and-ci.gotcha-busybox-bash`); a script that fetches must not make the shared repository shallow
  (`tools-and-ci.gotcha-shallow-fetch-in-shared-repo`).
- A new scenario tag must be in one of the workflow's tag lists (`tools-and-ci.invariant-scenario-one-runner-step`).
- `.github/` is in CODEOWNERS; hooks, settings and CLAUDE.md change only with the user's OK.
- "Fixes #N" in a PR closes the issue at the merge into staging, and a workflow flags it
  (`tools-and-ci.gotcha-closing-keywords`).
- The session waker and watcher were removed (#2994, PR #2997): do not write a spec that uses or extends them.
- A tool that starts a process on the PC must not take focus, send real input or show a console window
  (`tools-and-ci.invariant-agent-runs-leave-the-desktop-alone`).
- Repository text about the runner's hardware and count is stale in places
  (`tools-and-ci.runner-slots-and-locks` has the live facts).
