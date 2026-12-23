---
id: terrain.test-map-world-surface
title: Surface, river and worldgen tests
kind: test-map
area: terrain
areas: [terrain, water]
topics: [testing, rivers, worldgen, scenarios]
sources: [tests/scenarios/world_surface_consistency.cpp, tests/scenarios/world_rivers_stored.cpp, tests/scenarios/world_rivers_downstream.cpp, tests/scenarios/world_ponds.cpp, tests/scenarios/world_swamp_rivers.cpp, tests/scenarios/world_surface_views.cpp, tests/scenarios/worldgen_metrics.h, src/engine/erosion.cpp]
paths: [tests/scenarios, src/engine/rivers.cpp, src/engine/erosion.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: reviewed
---
Scenarios; the `world/*` ones carry tags `world, water, terrain` (the runner selects them through `world`):

- `world/rivers-stored` (#2523): the `.rivers` file exists and equals a fresh build (`contentHash`); it saves and
  loads back equal; another key and a damaged file are refused; the load is faster than the build.
- `world/rivers-downstream`: over 100 links and over 5 mouths; levels never rise and widths never shrink downstream
  (1e-4); walking the longest river the surface never rises 0.05 m, over 90% of points are wet, it ends under 3 m
  elevation. Fails on seed 2554 (`terrain.gotcha-seed-42-only`).
- `world/surface-consistency` (#2522): hard checks only for a network, falls and links existing, under 5% of plunge
  pool samples dry and under 2% of river sides open (GUESS). Everything else (fall floors, confluence steps, lake
  shores, perched water) is metrics; the level hash is a note.
- `world/ponds` (`--day`; seeds 42 and 1025335508): bake ponds > 0, ponds kept > 0, bake hollows showing water > 290
  (the file's header says 300).
- `world/swamp-rivers`: at least 100 river points in swamps; under 0.5% with the bed over 3 m above the ground.
- `world/surface-views`, `world/swamp-views` (nightly): captures; they assert only that the sites exist (a network,
  two confluences, a cliff, three falls; three swamp rivers 3 km apart).
- `worldgen/metrics-1` (tags `worldgen, bakes`; bakes in-process): every land biome has samples; the rest is
  metrics. `worldgen/metrics-8`: 8 seeds, weekly.
- `perf/elevation-cost` (tags `terrain, perf`): asserts a river network and points in all three bands; times are
  metrics.
- `perf/collision-query` (tags `terrain, perf`, #5707): asserts points on flat ground, gorge walls and cave floors;
  microseconds per collision query and per density sample are metrics.
- `terrain/place-dig-back`, `terrain/rmb-ground-only`, `terrain/mine-fragment-yield` (tag `world`): digging and
  placing on a sandbox world.
- Water's `water/river-on-ground`: see `water.test-map-water-scenarios`.

Unit tests: `ErosionBake.CacheLoadsAfterThePondTrim`, `ErosionBake.AbortStopsTheBakeAndWritesNoCache`,
`ErosionBake.ValleyDetailFollowsTheCorridor`, `Voxel.BiomeVariantsCoverTheirShares`, suite `Strata`. `rivers.cpp` has a
unit-test block too: suite `Rivers` - `LongProfileGradesSoftReachesAndHoldsResistantBeds` and
`LakeLevelIsTheSpillHeight` (#2526 step 5c: synthetic crater, spill switch set at runtime, lake level asserted = the
spill height) and `LakeSpillRuleABSpillsOverTheLowRim` (#2526 step 5c A/B: the same crater's RiverNetwork built twice,
RAYLIBGAME_LAKE_SPILL unset then set around each build; the lake level asserted at the highest fill off, at the spill
height on). `erosion.cpp` adds suite `ErosionLakes` - `FilledCellsMatchAnIndependentPriorityFlood` (#3677),
`DryBasinFixtureStaysDryInBakeAndReference`.

Tool: `--test-rivers` (#2605, closed: it failed on staging at 0.715 m).
