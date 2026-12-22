---
id: water.test-map-where-tests-run
title: Where water and frames scenarios run, and their known failures
kind: test-map
area: water
topics: [tests, scenarios, runner, ci, known-failures]
sources: [tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt, tools/ci/nightly_scenarios.txt, tools/ci/quarantine_list.sh, tools/ci/known_failures.txt, tools/ci/perf_budgets.txt, .github/workflows/selfhosted.yml, src/space/scenario.cpp:Matching, src/space/scenario.cpp:SkipList, tests/scenarios/fluid_flow_meter.cpp, tests/scenarios/fluid_pond.cpp]
paths: [tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt, tools/ci/nightly_scenarios.txt, tools/ci/known_failures.txt, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df kb-fold-water-flowmeter-971-976
status: draft
---
A scenario's world and tags decide where it runs.

- **Hosted null-GL shards** (`tools/ci/nogl_scenarios.sh`; its header says every PR): every sandbox-world scenario,
  less tags containing perf, visual, light, fx or local, less `nogl_exclude.txt`, less the quarantined names. No GPU
  fluid path there. Excluded Water scenarios: `fluid/u-bend`, `-cpu`, `-off`, `-off-cpu`, `water/film-on-tiles`.
- **Runner** (`selfhosted.yml`): only the tags fluid, frames, factory, craft, skills, world, caves, combat, creatures,
  audio, net. A PR's run takes the `scenario_map.txt` selection less the null-GL list; batch and full tiers run all.
- **Full tier only** (nightly): names in `nightly_scenarios.txt`, which a `tag:` or `all` selection skips in the
  other tiers (`RAYLIBGAME_SCENARIO_SKIP_FILE`); a scenario named outright still runs. Slow: `frames/still`,
  `fluid/flow`, `frames/net-correction`, `fluid/dam-break`, `fluid/leak`. Twins: `fluid/u-bend-cpu`,
  `fluid/mass-ledger-cpu`, `fluid/take-kind-cpu` (not `lava-spread-cpu`). Quarantined: `fluid/spring`,
  `fluid/slope-drain`, `fluid/luna-pour`, `frames/long-fall`, `frames/long-fall-pose`. The file also lists
  `fluid/u-bend-pressure` and `-cpu`: no such SCENARIO exists on staging (its comment calls them ladder's).
- **Pose twins** (`frames/*-pose`, tag `pose` only): the full tier's `tag:pose` step.
- **No runner tag, run by name:** tag `local`: `fluid/flow-meter`, `fluid/pond`, `water/river-bank-dig`,
  `-playtest`, `water/river-trench`, `water/river-dry`. Planet with tags water plus visual or light:
  `water/shore-dig`, `water/beach`. Tag `fluid-baseline`: `fluid/u-bend-off`, `-cpu`. `perf/water-shore` (tags perf,
  budget; limits in `perf_budgets.txt`).
- **Parity:** gone - the GPU sim and `--scenario-parity` were deleted (#4907, `water.cpu-only-fluid-sim`); the hash
  trace compares two CPU runs (`water.recipe-fluid-trace-ab`).
- Runner steps set `RAYLIBGAME_TIMING_GATES=0`: `timingLt` checks are judged on this PC only.

**Known failures** (`known_failures.txt`; do not re-diagnose): `fluid/flow` "the water went to sleep" (#2631 (fluid/flow sleep check));
`fluid/u-bend-off`, `-cpu` (#1168, by design); `frames/build-hold-pose` (#3763); `bench: half:` (#968); water lines
with an expiry date also cover `fluid/spring` (#1910), `frames/long-fall` (#2038), `fluid/slope-drain` (#3590) and
`fluid/column-records-cpu` (#4041). Lines come and go (an earlier version of this card listed #1759, #1773, #1512 and
`parity fluid/`, none of which is in the file now): check tools/ci/known_failures.txt for the current list.
`fluid/flow-meter` and `fluid/pond` are tag `local` scenarios, not runner-tag ones: they reach the runner only named outright, are not lines in that file, and their intermittent failures are tracked in issues (#1447, #1131, #1407, #1835).
