---
id: tools-and-ci.ci-tiers
title: Runner tiers (ci_plan.sh) - affected, batch, full, and how a PR's scenarios are chosen
kind: subsystem
area: tools-and-ci
topics: [ci, runner, tiers, scenario-map]
sources: [tools/ci/ci_plan.sh, tools/ci/scenario_map.txt, tools/ci/nightly_scenarios.txt, tools/ci/gpu_changes.sh, .github/CI.md#Tiers (#1871), ".github/workflows/selfhosted.yml", "#1871", "#2121", "#2219", "#2361", "#2706", "#2859", "#3902"]
paths: [tools/ci/ci_plan.sh, tools/ci/scenario_map.txt, tools/ci/nightly_scenarios.txt, tools/ci/gpu_changes.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2bb2ac99 kb-tools-ci-cards-inv
status: draft
---
`tools/ci/ci_plan.sh` runs in the `plan` job and writes `tier`, `skip`, `scenarios`, `server`, `gpu`, `regression`,
`sha`, `base` to `$GITHUB_OUTPUT`, plus one "CI tier: ..." summary line that says why.

**Tier by trigger:**
- the nightly cron `0 5 * * *`: `full`, without the regression;
- the weekly cron `0 5 * * 4` (#3902, Thursday 05:00 UTC): `full` with the regression;
- any other schedule: `batch` - `ci_plan.sh:30-33` matches the two crons by string, and an unknown cron falls to `batch`;
- a push (only `develop` triggers one): `full`;
- a dispatch with `tier=auto` on `staging`, `develop` or `main`: `batch`; on any other branch: `affected` (a PR's
  evidence);
- `tier=scheduled`: a batch that is skipped when its commit already carries the status `self-hosted/passed`;
- `tier=affected|batch|full`: as asked. `regression=headless` adds the regression to any tier.

**What a tier runs:** affected = the build, the GPU check if `gpu_changes.sh` matches the diff from the merge base,
only the mapped scenarios, server and join tests only when mapped. Batch = every runner scenario except the names in
`nightly_scenarios.txt`, the server and join tests, fluid parity. Full = the batch plus those slow scenarios and twins,
pose twins, world generation metrics, the soak. The perf budgets are in no tier: a dispatch with `perf=true` runs them at any tier (#3568). (#3902: on a full run several of those slow steps are gated to the weekly Thursday cron or to their own input - the pose twins, the drawing/scenario full tag list, worldgen's full tag list on a Thursday scheduled run; .github/workflows/selfhosted.yml:343-345, :581, :618, :734 - see `tools-and-ci.selfhosted-workflow`.)

**The affected set.** The diff is taken against the merge base with `origin/staging` or `origin/ladder`, whichever
gives fewer files (`ladder` is gone since #2381; the loop is a leftover, #2976). Then, per changed file:
- a `tests/scenarios/*.cpp` file adds its own `SCENARIO("...")` names, unless a `s.tags = {...}` in the file has perf, visual, fx,
  light or local (then the whole file adds nothing), and unless the name is a slow (not quarantined) line of
  `nightly_scenarios.txt`;
- every `scenario_map.txt` line (`<regex> | <targets>`) whose regex matches adds its targets: names, `tag:X`, `ALL`,
  `SERVER`, or `MAIN` (main.cpp: `ALL` when the diff touches the argv loop, window or config startup or `Scenario*(` calls, else
  `SERVER`, `tag:world`, `tag:frames`);
- a `src/` or `resources/` file no line matches adds the `DEFAULT` line's targets (`tag:world`).
A mapped name with no `SCENARIO("name"` on the branch is dropped. Docs and tools alone give an empty set. No merge
base gives `ALL`.

**Repeat runs.** In the affected tier a commit that already has a finished run repeats that run's verdict without
running; the `plan` job fails with "already failed in run N" after a red one. `-f force=true` runs it again
(`tools-and-ci.selfhosted-workflow`).

**Do not dry-run it in the shared PC repository.** In the affected tier `ci_plan.sh` runs
`git fetch --depth=300 origin <base>` with no is-shallow test (unlike `gpu_changes.sh`, `known_list.sh` and
`reservation_clash.sh`), which would make a full clone shallow (`tools-and-ci.gotcha-shallow-fetch-in-shared-repo`;
read from the code, not run). `--dry` is accepted and changes nothing. To see a plan, read the `plan` job's summary
line of a real run.

Do not: map narrowly when unsure (a miss surfaces only in the next batch); put a local-only scenario in the map.
