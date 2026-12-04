---
id: tools-and-ci.nogl-shards
title: The hosted null-GL scenario shards (nogl_scenarios.sh)
kind: subsystem
area: tools-and-ci
topics: [ci, hosted, scenarios, null-gl]
sources: [tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt, tools/ci/quarantine_list.sh, tools/ci/known_list.sh, .github/workflows/pr-checks.yml, src/platform/rcore_headless.c, tests/scenarios/harness_exit_code.cpp, "#1960", "#2123", "#2137"]
paths: [tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt, .github/workflows/pr-checks.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
`tools/ci/nogl_scenarios.sh GAME SHARD COUNT [OUTDIR]` runs one shard; `... GAME list` prints the selection. Hosted CI
runs 8 shards per PR with the Linux job's binary (job "Null-GL scenarios N/8", step limit 16 min). The script exports
`RAYLIBGAME_NO_GL=1`: the game draws nothing and the GPU paths are off, so the sim, input, UI state, saves and net
logic are covered with no runner time.

**Selection:** the lines of `game --scenario-list` whose world is `sandbox`, minus any whose tags contain perf, visual,
light, fx or local, minus the names in `tools/ci/nogl_exclude.txt`, minus the quarantined names
(`quarantine_list.sh --names`). The sorted list is dealt to shards: shard S of C takes every C-th name.

**Verdict of a shard:** each `scenario: NAME -> FAIL|TIMEOUT|ERROR` line is marked known when it matches a
`(nogl only)` line of `known_failures.txt` (this checkout's plus staging's), else NEW. The shard passes when there is
no NEW failure, every picked scenario printed a verdict (fewer verdicts means a crash), and the game's exit code is 0,
or 1 with only known failures.

**Self-test (shard 1 only):** `harness/exit-code` is run with `RAYLIBGAME_SCENARIO_SELFTEST_FAIL=1` and must exit 1
(#2137: a failed single-name run once exited 0).

The affected tier on the runner subtracts this script's `list` from its own selection, so a sandbox scenario that runs
here does not run again on the runner for a PR.

When a scenario fails here but passes on the runner (`scenario_history(name)`): it needs the GPU path, add it to
`nogl_exclude.txt` with the reason. A tracked flake gets a known line ending `(nogl only)`.

Do not: expect fluid GPU behaviour here (`water.test-map-where-tests-run`); give a sandbox scenario a tag that
contains one of the five excluded words unless it must not run here.
