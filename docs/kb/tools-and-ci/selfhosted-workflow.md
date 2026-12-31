---
id: tools-and-ci.selfhosted-workflow
title: The self-hosted workflow (selfhosted.yml) - jobs and steps on the deweyserver runner
kind: subsystem
area: tools-and-ci
topics: [ci, runner, github-actions, gpu]
sources: [.github/workflows/selfhosted.yml, tools/ci/selfhosted_env.sh, tools/ci/gpu_changes.sh, tools/ci/lfs_models.sh, tools/ci/save_summary.sh, .github/CI.md#Self-hosted (deweyserver), "#1016", "#1028", "#2120", "#2117", "#2219", "#2706", "#3902", "#3408"]
paths: [.github/workflows/selfhosted.yml, tools/ci/selfhosted_env.sh, tools/ci/gpu_changes.sh]
confidence: code-verified
supersedes: [tools-and-ci.gotcha-dispatch-cancels-run, tools-and-ci.gotcha-repeat-run-verdict]
verified: 2026-12-22 1c36ae1f kb-tools-batch3
status: draft
---
**Triggers:** a push to `develop`, the crons `0 5 * * *` (the nightly) and `0 5 * * 4` (the weekly run, Thursday
05:00 UTC, #3902), and `workflow_dispatch` with inputs `ref`, `tier` (auto, affected, batch, scheduled, full),
`regression` (none, headless), `regression_sets`, `fluid_pressure`, `extra_scenarios`, `perf` (on demand only, any
tier, #3568), `gpu_state` (the GPU state sampler, on demand only), `drawing` (the weekly run does), `pose` (the weekly
run does), `planted` (the weekly run does), `force`. Every job is skipped unless the repository
variable `SELF_HOSTED_ENABLED` is `true`. The branch built is `REF`: the `ref` input, else the integration branch for
a schedule (`vars.INTEGRATION_BRANCH`, default `staging`), else the branch the run started on.

**Jobs**, seven, not sequential: `plan` -> `package` -> `linux-gpu` and `linux-cpu` in parallel -> `perf` ->
`regression` -> `passed`. Every `if` also requires `vars.SELF_HOSTED_ENABLED == 'true'` and the repository check.
1. `plan` (hosted `ubuntu-latest`): `tools/ci/ci_plan.sh` picks the tier and scenarios (`tools-and-ci.ci-tiers`).
2. `package` (75 min, needs `plan`): the Linux server build through `tools/build_linux.sh --inside`, `game_tests`, the
   tarball artifact `raylibgame-server-linux-x86_64`. Skipped in the affected tier.
3. `linux-gpu` (90 min in the affected tier, 210 otherwise, #3408; needs `plan` + `package`, the server GPU, runs with
   `linux-cpu`): LFS models (`tools/ci/lfs_models.sh`), paths and slot (`tools/ci/selfhosted_env.sh`),
   `tools/ci/gpu_changes.sh`, an incremental build, the run folder (the `nvidia-smi` sampler, only with `gpu_state=true`), then: the GPU bit-exact
   check (`--seed 42 --bench 3 --test-terrain-gpu`, only when `gpu_changes.sh` says so); fluid parity with the
   pressure pass (the batch and full tiers, gated on `gpu_changes.sh`, informational); the GPU fluid scenarios step is
   gone (#3993, part of #3987; its leftover log references in the file are inert,
   `tools-and-ci.gotcha-gpu-fluid-step-leftovers`); drawing scenarios (`RAYLIBGAME_SCENARIO_PICTURES: only`: the
   affected ones on a PR's run, the cpu job's whole selection outside it only on the weekly cron or `drawing=1`,
   #3902); the affected tier with `AFFECTED != ALL` takes the path-mapped list, every other run the full
   `tag:fluid,tag:frames,tag:factory,tag:craft,tag:skills,tag:world,tag:caves,tag:combat,tag:creatures,tag:audio,tag:net` list;
   then "Failures, known or NEW" (`tools-and-ci.failure-marking`), the GPU sample summary (`gpu_state=true` only),
   `tools/ci/save_summary.sh gpu`, the artifact `selfhosted-gpu-results`.
4. `linux-cpu` (270 min in the full tier, 180 otherwise, plus 30 outside schedule runs and the affected tier for the S0
   report step, #5854; needs `plan` + `package`, the PC runner's CPU): LFS models,
   paths and slot, an incremental build, the run folder (sampler with `gpu_state=true`), the erosion bake warm-up (`world/stones-per-biome`)
   and the GL context check; the scenarios, either "Affected scenarios only" or "parts 1 and 2 at the same time"
   (part 1 `tag:fluid,tag:frames,tag:factory`; part 2 `tag:craft,tag:skills,tag:world,tag:caves,tag:combat,
   tag:creatures,tag:audio,tag:net`, `RAYLIBGAME_SCENARIO_GPU_FLUID: skip`); pose twins (`tag:pose`, full tier and
   the Thursday cron or `pose=1`, #3902); world generation metrics (full tier; `worldgen/metrics-1`, all of
   `tag:worldgen` only on a scheduled Thursday run, #2694); extra scenarios when asked; `tools/test_server.sh` and
   `tools/test_join.sh` when the plan says `server=true`; the server soak (`tools/test_server_soak.sh`: its step says
   "nightly only" but its `if` is any full-tier run, not just the cron, #2735); then "Failures, known or NEW", the
   GPU sample summary (`gpu_state=true` only), `tools/ci/save_summary.sh cpu`, the artifact `selfhosted-test-results`; the release test build (full tier, #3213);
   last, "S0 water with the switch on" (`tools/ci/s0_report.sh` with the list `tools/ci/s0_report.txt`; report-only,
   30 min; not on schedule runs or in the affected tier, #5854).
5. `perf` (240 min, needs `plan`, `package`, `linux-cpu` and `linux-gpu`: it shares the GPU lock, #3408; only a dispatch
   with `perf=true`, any tier, #3568; it always sets `GPU_STATE=1`): LFS models, paths and slot, an incremental build,
   the run folder (sampler), the bake warm-up; the report-only perf budgets (`tag:budget` 3 times under an exclusive
   GPU lock, `PERF_BUDGETS_ENFORCE=0`; the limits file by GPU vendor, see `tools-and-ci.switch-perf-budgets-enforce`),
   the GPU sample summary, the artifact `selfhosted-perf-results`.
6. `regression` (90 min per shard, needs `plan`, `package`, `linux-cpu` and `perf`, `!cancelled()`): 4 shards of
   `tools/regression.sh --only headless` (`tools-and-ci.regression-split`); the weekly Thursday cron or
   `regression=headless` only; `regression_sets` takes `planet`, `eroded`, `multiplayer`.
7. `passed` (hosted, needs all five): posts the commit status `self-hosted/passed` after a batch or full run with
   0 NEW failures; the timed batch's plan skips the commit on it (#2219).

**What decides red.** The scenario, parity, pose, worldgen, perf, server and join steps are `continue-on-error`
(each scenario step has a 60 min limit): they report. The "Failures, known or NEW" step fails the job on a NEW failure. The build and the GPU check fail the job
themselves. A green GPU job with amber steps means known failures only.

**Environment the workflow sets for scenarios:** `RAYLIBGAME_SCENARIO_NO_RENDER` (1 for every run, both crons included),
`RAYLIBGAME_SCENARIO_SKIP_FILE` (outside the full tier), `RAYLIBGAME_BAKE_MUST_HIT=1`, `RAYLIBGAME_TIMING_GATES=0`,
`RAYLIBGAME_FLUID_PRESSURE`. Each has a switch card. The load gate's cap is `WAIT_LOAD_S` (s).

**Gotcha: a pipe hides the exit code.** No step in selfhosted.yml sets `shell:`, and the default Linux shell does not set
`pipefail` (GitHub behaviour). A step ending in `... | tee <log>` whose failure must count writes `set -o pipefail` in its
`run: |` block, as the server, soak and planted-failure steps do; keep that form rather than adding a `shell:` key.

**Gotcha: a second dispatch cancels the first (#2117).** The `concurrency` group is the workflow, the branch built and
a class (the concurrency block), plus its cron for a schedule run: class `full` = a push to develop,
`tier=full`, or the nightly cron; `timed` = any other schedule run - the weekly cron, #3902 - or
`tier=scheduled`; else `run`. Every schedule run's group carries its cron, which no push or dispatch shares;
`cancel-in-progress` is false for schedule runs and `tier=scheduled`: a nightly is never cancelled. In class `run`
(a PR's evidence, manual batches) the newest dispatch on a branch cancels the older one, queued or running; class
`full` (push, `tier=full`) is cancelled only by a newer full run. On Thursday the nightly and the weekly
run in parallel. Push all fixes, look for a run in progress (`ci_summary(branch=...)`), then dispatch once.

**Gotcha: re-dispatching the same commit repeats the verdict (#2706).** In the affected tier `ci_plan.sh` finds a
finished run on the commit, sets `skip=true` and repeats its result; after a red one the `plan` job fails with
"already failed in run N; dispatch with force=true". Retry a flake with `-f force=true`; a new commit always runs. A
`plan`-only run is not evidence.

Stale comments in the file: "the 4-h batch", "default branch, main" (the default branch is `staging`), "the GPU is
shared by three runners" (two: `tools-and-ci.runner-slots-and-locks`), a note that the server and join steps fail
the job themselves, the regression input description "(the nightly does)" (:34: the weekly run, #3902, and
`regression=headless` run it too), and "The nightly runs two shards at a time" (:860: now any schedule run, :870).

Do not: add `pull_request` (`tools-and-ci.invariant-no-pr-trigger-on-runner`); reorder or reword the four
`--scenario tag:` lists without static check 5 in mind (`tools-and-ci.invariant-scenario-one-runner-step`).

**Two more scenario steps (#3408, #3537; added 2026-12-12).** The "GPU fluid scenarios" step is gone (#3993, part of #3987): its leftover log references in selfhosted.yml (the `rm -f` cleanup list, the mark_failures.sh arguments, the artifact upload paths) are inert, the cpu job still sets `RAYLIBGAME_SCENARIO_GPU_FLUID: skip` (#3537) and the `-cpu` twins of those scenarios still run (`tools-and-ci.gotcha-gpu-fluid-step-leftovers`). "Drawing scenarios" runs with `RAYLIBGAME_SCENARIO_PICTURES: only`: the scenarios that need to draw, which a runner that cannot draw (the PC runner, WSL D3D12, sets `skip`) leaves out. A new fluid or drawing scenario must be tagged so that exactly one of these steps picks it up; check 5 of `tools/ci/static_checks.sh` covers the tag lists.
