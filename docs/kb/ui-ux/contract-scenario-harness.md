---
id: ui-ux.contract-scenario-harness
title: "Scenario harness contract: auto-globbed files, ScenarioDef defaults, idle waits, flyMode"
kind: contract
area: ui-ux
topics: [scenarios, test-rigs]
sources: ["src/space/scenario.h:ScenarioDef", "src/engine/world.h:WorldIdle", "#500", "src/space/scenario.cpp:ScenarioCtx::camera", src/space/playersession.cpp]
paths: [src/space/scenario.h, CMakeLists.txt, src/engine/world.h, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
Scenario files under tests/scenarios/*.cpp are picked up automatically: CMakeLists globs them (`file(GLOB SCENARIO_SOURCES ... CONFIGURE_DEPENDS)`); a new scenario needs no build-file edit. `ScenarioDef` (scenario.h) defaults: `seed = 42`, `timeout = 180.0` wall seconds (loading excluded). Steps wait on sim state: `c.T` (sim seconds) plus `WorldIdle()` (world.h) is the standard settled predicate. Terrain writes go through `World::ApplyTerrainEdits` (`EditCause` in terrainjournal.h, `TerrainEdit` in voxel.h). A loaded save re-runs generation: LoadWorldSave calls regenerateWorld (world.cpp). Scenario setup sets `player.flyMode = true` (scenario.cpp) while Player init sets it false (player.cpp) - gravity/falling scenarios must turn fly off first.

**No world:** `s.needsWorld = false` (#2249) lets steps run with no worldgen; `c.body` is then null. The global `inventory` (the local PlayerSession's, src/space/playersession.cpp) still exists, so pure item or trade logic can be tested there.

**`c.camera` moves the player:** `ScenarioCtx::camera(eye, target, up)` (scenario.cpp) sets `player.flyMode = true` and puts `player.position` at the eye. Read and cache the feet position before the first call; recomputing the eye from `player.position` afterwards climbs by the eye height every frame.

Do not hand-maintain a scenario list in CMake; do not wait on wall time where c.T and WorldIdle will do.
