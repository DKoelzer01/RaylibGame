---
id: terrain.test-map-caves
title: Cave tests and what each asserts
kind: test-map
area: terrain
topics: [caves, tests, scenarios]
sources: [tests/scenarios/caves_islands.cpp, tests/scenarios/caves_block_cost.cpp, tests/scenarios/caves_chunk_build.cpp, tests/scenarios/caves_walk_to_mantle.cpp, tests/scenarios/caves_connector_view.cpp, tests/scenarios/caves_sinkhole.cpp, tests/scenarios/caves_fissure_view.cpp, src/engine/voxel.cpp, tools/ci/nightly_scenarios.txt, src/space/caveislands.cpp:ChamberSplitFor, src/space/caveislands.cpp:CaveIslands_Measure, src/space/scenario.cpp:Record, src/space/main.cpp, "#3591"]
paths: [tests/scenarios, src/engine/voxel.cpp, tools/ci/nightly_scenarios.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Scenarios, all tagged `caves` (planet world, the harness's default seed). "Nightly" = listed in
`tools/ci/nightly_scenarios.txt` (full tier only).

- `caves/islands` (nightly, about 357 s): floating rock per room within budget: chamber <= 17 m^3, cavern <= 590 m^3
  (budgets = measured + ~10%), sheet cave <= 13.8 m^3 (GUESS); asserts >= 10 chambers and >= 1 cavern to judge.
  It also notes (diagnostics, no gate) where chamber floating rock sits: m^3 by height above the floor, below the
  dome top, and by nearest feature (`src/space/caveislands.cpp:ChamberSplitFor`, `FeatureAt`).
- `caves/block-cost`, `caves/chunk-build` (also `perf`): block-cost asserts only "blocks measured (>= half)";
  chunk-build asserts "chunks without a height grid (0)" and "chunks built (>= half)". All ms values are metrics.
- `caves/walk-to-mantle` (nightly): a walk from a cave mouth reaches the deep band and ends within 40 m of the
  mantle.
- `caves/connector-view` (nightly): connectors into both deeper bands within 1.5 km; none blocked by rock on its axis.
- `caves/sinkhole` (also `world`): a sinkhole or shaft within 5 km, the nearest shaft entrance within 1,000 m;
  density under `ISO_LEVEL` 3 m and 6 m down it.
- `caves/fissure-view`: a fault fissure 1-8 m wall to wall, at least three times as tall, running 30 m or more,
  3 m or more of rock over the roof.
- Views (nightly): `caves/cavern-view`, `caves/chamber-view` (within 3 km), `caves/geode-view` (1.5 km),
  `caves/crystal-view` (6 km); the last two also assert a hollow centre and a gem-ore lining.
- Biome cave views: `caves/ice-view`, `fungal-view`, `salt-view`, `vent-view` (the region's
  passage exists and its material covers a set share of ray hits); `caves/ice-forms-view` (formations in Frozen
  passages: solid, ice, nine in ten or more hanging from rock); `caves/mineshaft-view` (structures),
  `caves/gem-eye-scan` (gems, suit).

Unit tests, suite `Voxel` in `src/engine/voxel.cpp`: `CaveBandsByDepth`, `CaveBandNetworksKeepToTheirDepths`,
`CaveConnectorsJoinTheBands`, `FaultFissuresFollowTheFaultLines`, `ChamberCentreIsNoEntrance`,
`ChamberCellsCanHaveAnEntrance`, `CaveQueriesAtTheCentreReturnNothing`. Also `CaveKinds.*` and
`DepthTable.BandsAndTheirOrder`.

Tools: `--cave-stats R [D]`, `--cave-islands`, `--test-caves` (`terrain.gotcha-slow-terrain-tools`). `--cave-stats`
samples each column from 14 m over the surface down to D m (default 80): without D it sees the shallow network only, and
it gives no per-band figures.

**A `caves/islands` budget failure** (#3591):
- It is not load: `CaveIslands_Measure` samples `baseDensity` on a fixed grid, rooms on worker threads, and sums them in
  listed order, so the thread count cannot change a volume. Look for a generation or room-sample change (a deadline or
  timeout is a different failure).
- The measured numbers are already in the run's log, pass or fail: each `scenario: check floating rock ...` line ends in
  `<per room> m^3 (<total> in <rooms>)`. Recalibrating `kPerChamber` / `kPerCavern` / `kPerSheet` needs no new run.

Timing metrics are not gates: compare them yourself, at -O3, on the same chunk set.
