---
id: water.test-map-where-tests-run
title: Where water and frames scenarios run, and their known failures
kind: test-map
area: water
topics: [tests, scenarios, runner, ci, known-failures]
sources: [tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt, tools/ci/nightly_scenarios.txt, tools/ci/quarantine_list.sh, tools/ci/known_failures.txt, tools/ci/perf_budgets.txt, .github/workflows/selfhosted.yml, src/space/scenario.cpp:Matching, src/space/scenario.cpp:SkipList, tests/scenarios/water_contact_spots.cpp:DefineContact]
paths: [tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt, tools/ci/nightly_scenarios.txt, tools/ci/known_failures.txt, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
A scenario's world and tags decide where it runs.

- **Hosted null-GL shards** (`tools/ci/nogl_scenarios.sh`, every PR): sandbox-world scenarios, less tags perf, visual,
  light, fx, local, less `nogl_exclude.txt` (water: `fluid/u-bend*`, `fluid/column-records*`, `water/film-on-tiles`,
  `water/height-surface*`) and the quarantined.
- **Runner** (`selfhosted.yml`): tags fluid, frames, factory, craft, skills, world, caves, combat, creatures, audio,
  net, trader-llm. A PR takes the `scenario_map.txt` selection less the null-GL list; batch and full tiers run all.
- **Full tier only:** names in `nightly_scenarios.txt` (a `tag:` selection skips them elsewhere; naming one runs it).
  Slow: `frames/still`, `frames/net-correction`, `fluid/dam-break`, `fluid/leak`. CPU twins: `fluid/u-bend-cpu`,
  `fluid/mass-ledger-cpu`, `fluid/take-kind-cpu`. Quarantined water and frames: `fluid/flow`, `fluid/spring`,
  `fluid/slope-drain`, `fluid/luna-pour`, `frames/long-fall`, `frames/long-fall-pose`.
- **Pose twins** (`tag:pose`): full tier, only the weekly Thursday run or `pose=1`.
- **No runner tag, run by name:** tag local: `fluid/flow-meter`, `fluid/pond`, `water/river-bank-dig`, `-playtest`,
  `water/river-trench`, `water/river-dry`. `water/shore-dig`, `water/beach`, `water/contact-*` (tags water plus visual
  or light). Tag fluid-baseline: `fluid/u-bend-off`, `-cpu`. `perf/water-shore` (limits in `perf_budgets.txt`).
  `RAYLIBGAME_CONTACT_SMALL=1` quarters the contact ticks.
- The GPU fluid sim and parity runs are gone (`water.cpu-only-fluid-sim`).
- Runner steps set `RAYLIBGAME_TIMING_GATES=0`: `timingLt` checks are not judged there.

**Known failures:** read `tools/ci/known_failures.txt` and do not re-diagnose a listed line. Water lines there include
`fluid/u-bend-off`, `-cpu` (#1168, by design), `fluid/flow` (#2631) and `bench: half:` (#968).
