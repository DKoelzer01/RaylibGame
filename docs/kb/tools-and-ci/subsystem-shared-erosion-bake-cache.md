---
id: tools-and-ci.subsystem-shared-erosion-bake-cache
title: "Scenario runs borrow and give back a shared erosion bake cache; a killed run never seeds it"
kind: subsystem
area: tools-and-ci
topics: [scenarios, erosion-cache, code_worker]
sources: ["src/space/scenario.cpp:Scenario_Setup", "src/space/scenario.cpp:Scenario_Shutdown", "src/engine/world.cpp:JoinedErosionCachePath", "src/engine/world.cpp:ErosionCachePath", "src/engine/erosion.cpp:PlanetErosion::save", "src/engine/voxel.cpp", "tools/llm-bench/bin/testcmd.sh", "#1285", "#4089"]
paths: [src/space/scenario.cpp, src/engine/world.cpp, src/engine/erosion.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1c36ae1f kb-tools-batch3
status: draft
---
Scenario runs borrow a shared erosion bake cache instead of re-baking. Scenario_Setup in src/space/scenario.cpp copies the shared saves/bench.sav.erosion, or saves/sandbox.sav.erosion for a Sandbox world, into the scratch dir as world.sav.erosion, then sets the world save path there. The key: seed plus world-gen parameter text plus body list (JoinedErosionCachePath in src/engine/world.cpp); runtime flags and env vars are not gen params. ErosionCachePath() returns the SetErosionCachePath override (multiplayer join) or the save path plus .erosion. Scenario_Shutdown gives the scratch bake back only when it exists and either no shared file exists or the run baked over a file of the same seed, and never for a scenario that sets its own wind or erosion env (tools-and-ci.gotcha-foreign-seed-scenario-cache). PlanetErosion::save (src/engine/erosion.cpp) refuses an aborted bake: a run killed mid-bake writes nothing and never reaches shutdown, so probe jobs cannot seed the cache unless a bake fits inside the harness test-command limit (tools/llm-bench/bin/testcmd.sh). The shared file is one finished planet erosion bake per key, reused by every later scenario run whose key matches. RAYLIBGAME_BAKE_THREADS in src/engine/voxel.cpp speeds the bake but changes no limit: a perf/ or soak/ run fails on any loading timeout (tools-and-ci.invariant-perf-soak-load-timeout-fails).
