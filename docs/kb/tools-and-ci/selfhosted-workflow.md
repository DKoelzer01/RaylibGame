---
id: tools-and-ci.selfhosted-workflow
title: The self-hosted workflow (selfhosted.yml) - jobs and steps on the deweyserver runner
kind: subsystem
area: tools-and-ci
topics: [ci, runner, github-actions, gpu]
sources: [.github/workflows/selfhosted.yml, tools/ci/selfhosted_env.sh, tools/ci/gpu_changes.sh, tools/ci/lfs_models.sh, tools/ci/save_summary.sh, .github/CI.md#Self-hosted (deweyserver), "#1016", "#1028", "#2120", "#2117", "#2219", "#2706"]
paths: [.github/workflows/selfhosted.yml, tools/ci/selfhosted_env.sh, tools/ci/gpu_changes.sh]
confidence: code-verified
supersedes: [tools-and-ci.gotcha-dispatch-cancels-run, tools-and-ci.gotcha-repeat-run-verdict]
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
**Triggers:** a push to `develop`, the cron `0 5 * * *` (the nightly, the only schedule), and `workflow_dispatch` with
inputs `ref`, `tier` (auto, affected, batch, scheduled, full), `regression` (none, headless), `regression_sets`,
`fluid_pressure`, `extra_scenarios`, `force`. Every job is skipped unless the repository variable
`SELF_HOSTED_ENABLED` is `true`. The branch built is `REF`: the `ref` input, else the integration branch for a
schedule (`vars.INTEGRATION_BRANCH`, default `staging`), else the branch the run started on.

**Jobs**, each after the one before:
1. `plan` (hosted `ubuntu-latest`): `tools/ci/ci_plan.sh` picks the tier and scenarios (`tools-and-ci.ci-tiers`).
2. `package` (75 min): the Linux server build through `tools/build_linux.sh --inside`, `game_tests`, the tarball artifact
   `raylibgame-server-linux-x86_64`. Skipped in the affected tier.
3. `linux-gpu` (120 min; 210 in the full tier): LFS models (`tools/ci/lfs_models.sh`), paths and slot
   (`tools/ci/selfhosted_env.sh`), `tools/ci/gpu_changes.sh`, an incremental build, then:
   the GPU bit-exact check (`--seed 42 --bench 3 --test-terrain-gpu`, only when `gpu_changes.sh` says so); one planet
   scenario to warm the erosion bake (`world/stones-per-biome`); fluid parity (batch and full, informational); the
   scenarios, either "Affected scenarios only" or "parts 1 and 2 at the same time" (part 1 `tag:fluid,tag:frames,
   tag:factory`; part 2 `tag:craft,tag:skills,tag:world,tag:caves,tag:combat,tag:creatures,tag:audio,tag:net`); in the
   full tier also pose twins (`tag:pose`), world generation metrics (`worldgen/metrics-1`; all of `tag:worldgen` only
   in the Thursday 05:00 UTC nightly, #2694), perf budgets and the server soak; extra scenarios
   when asked; `tools/test_server.sh` and `tools/test_join.sh` when the plan says `server=true`; then "Failures, known
   or NEW" (`tools-and-ci.failure-marking`), the GPU sample summary, `tools/ci/save_summary.sh gpu`, the artifact
   `selfhosted-test-results`.
4. `regression`: 4 shards of `tools/regression.sh --only headless` (`tools-and-ci.regression-split`); the nightly or
   `regression=headless` only; `regression_sets` takes `planet`, `eroded`, `multiplayer`.
5. `passed` (hosted): posts the commit status `self-hosted/passed` after a batch or full run with 0 NEW failures.

**What decides red.** The scenario, parity, pose, worldgen, perf, server and join steps are `continue-on-error`
(each scenario step has a 60 min limit): they report. The "Failures, known or NEW" step fails the job on a NEW failure. The build and the GPU check fail the job
themselves. A green GPU job with amber steps means known failures only.

**Environment the workflow sets for scenarios:** `RAYLIBGAME_SCENARIO_NO_RENDER` (1 except in the nightly),
`RAYLIBGAME_SCENARIO_SKIP_FILE` (outside the full tier), `RAYLIBGAME_BAKE_MUST_HIT=1`, `RAYLIBGAME_TIMING_GATES=0`,
`RAYLIBGAME_FLUID_PRESSURE`. Each has a switch card.

**Gotcha: a second dispatch cancels the first (#2117).** The `concurrency` group is the workflow, the branch built and
a class. In class `run` (a PR's evidence, manual batches) the newest dispatch on a branch cancels the older one,
queued or running; class `full` (nightly, push to develop, `tier=full`) is cancelled only by a newer full run;
`tier=scheduled` never. Push all fixes, look for a run in progress (`ci_summary(branch=...)`), then dispatch once.

**Gotcha: re-dispatching the same commit repeats the verdict (#2706).** In the affected tier `ci_plan.sh` finds a
finished run on the commit, sets `skip=true` and repeats its result; after a red one the `plan` job fails with
"already failed in run N; dispatch with force=true". Retry a flake with `-f force=true`; a new commit always runs. A
`plan`-only run is not evidence.

Stale comments in the file: "the 4-h batch", "default branch, main" (the default branch is `staging`), "the GPU is
shared by three runners" (two: `tools-and-ci.runner-slots-and-locks`), and a note that the server and join steps fail
the job themselves.

Do not: add `pull_request` (`tools-and-ci.invariant-no-pr-trigger-on-runner`); reorder or reword the four
`--scenario tag:` lists without static check 5 in mind (`tools-and-ci.invariant-scenario-one-runner-step`).

**Two more scenario steps (#3408, #3537; added 2026-12-12).** "GPU fluid scenarios" runs the GPU twins of fluid scenarios on the server GPU (the cpu job sets `RAYLIBGAME_SCENARIO_GPU_FLUID: skip`; the step fails with "the listing found none" when its list is empty). "Drawing scenarios" runs with `RAYLIBGAME_SCENARIO_PICTURES: only`: the scenarios that need to draw, which a runner that cannot draw (the PC runner, WSL D3D12, sets `skip`) leaves out. A new fluid or drawing scenario must be tagged so that exactly one of these steps picks it up; check 5 of `tools/ci/static_checks.sh` covers the tag lists.
