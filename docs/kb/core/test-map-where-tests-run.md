---
id: core.test-map-where-tests-run
title: "Where each kind of check runs: hosted CI, the runner, the sandbox, this PC"
kind: test-map
area: core
areas: [core, tools-and-ci]
topics: [tests, ci, runner, sandbox, slot]
sources: [.github/CI.md, tools/ci/nogl_scenarios.sh, tools/sandbox.sh, tools/regression.sh, tools/ci/known_failures.txt, "docs/notes/testing.md Where tests run", "CLAUDE.md Testing", "CLAUDE.md The machine slot", "#1016", "#1960", "#2123", "#1477"]
paths: [.github/CI.md, .github/workflows/pr-checks.yml, .github/workflows/selfhosted.yml, tools/ci/nogl_scenarios.sh, tools/sandbox.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
| where | what runs | how |
|---|---|---|
| **Hosted CI** (`pr-checks.yml`, every PR; required check "CI ok") | static checks; Linux and Windows builds (PRs into `staging` skip Windows) + `game_tests`; a server smoke test; **null-GL scenarios** in 8 shards (sandbox-world scenarios without the tags perf, visual, light, fx, local, minus `tools/ci/nogl_exclude.txt`) | push, read `gh_ci_summary`; never rerun unit tests locally to check a PR |
| **Runner on deweyserver** (`selfhosted.yml`; GPU) | `--test-terrain-gpu` bit-exactness, headless scenarios on the GPU paths, server and join tests, the headless regression half | `gh workflow run selfhosted.yml -r <branch>`; read `ci_summary`, `scenario_history` |
| **Sandbox on deweyserver** | your last **commit**, Linux headless, -O1, one command | `core.recipe-sandbox`; no slot |
| **This PC** (machine slot) | rendering, UI, camera feel, captures, timing (quiet slot, -O3), the local regression half | `tools/slot.sh request <minutes> [quiet] <what>`, run, `tools/slot.sh free`; 15 minutes at most |

Facts to plan a test by:
- A **sandbox-world** scenario without a pixel or timing tag runs on every PR with no GPU (`core.null-gl-cpu-paths`).
  A **planet** scenario needs the runner (it selects by tag: `water.test-map-where-tests-run`) or this PC.
- Runner evidence: label the PR `runner-evidence` and start a runner run on its head SHA.
- Known failures are in `tools/ci/known_failures.txt`: do not re-diagnose them.
- The runner is much slower than this PC (`core.gotcha-red-test-is-the-test`) and every scenario step of
  selfhosted.yml sets `RAYLIBGAME_TIMING_GATES=0`: `c.timingLt` is only reported there (scenario.cpp).
- What a runner run covers (selfhosted.yml, labels `self-hosted, linux, raylibgame-linux, gpu`): a PR's run takes only
  the scenarios `tools/ci/scenario_map.txt` maps to its changed files, minus those the null-GL shards already ran. A
  full run takes part 1 (tags fluid, frames, factory) and part 2 (craft, skills, world, caves, combat, creatures,
  audio, net) side by side; `tag:pose` and world generation metrics only in the full tier (nightly,
  integration branches); perf budgets only on a dispatch with `perf=true` (#3568). A scenario with none of those tags must be local-only (static check 5).
- This is the user's home PC: a window an agent opens stays unfocused, and no real keyboard or mouse input is ever
  injected (CLAUDE.md, "The machine slot").
- Every local batch: `timeout 900 bash -c '...'`; check it 15-45 s after starting.
- Perf numbers are invalid while another session compiles or runs. Nothing runs here while the user playtests.

Default for a spec: a sandbox-world scenario or a unit test, so hosted CI proves it on every PR.
