---
id: space.recipe-cavegas-unit-tests
title: "Cave gas unit tests: stack-construct a Planetoid; CaveGas_TestAdd ids start at a base above every seed id"
kind: recipe
area: space
topics: [cave-gas, testing, planetoid]
sources: [src/space/cavegas.cpp, src/space/cavegas.h, src/engine/worldtypes.h, "#3907", "#2109"]
paths: [src/space/cavegas.cpp, src/space/cavegas.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 fact-check
status: draft
---
**Stack-construct a body.** `CaveGas_TestAdd` and `CaveGas_BlastSeen` take a `const Planetoid&`; TestAdd does not use `player.nearest` (cavegas.h, #2109: under a spawn's loading screen the player is not updated yet and nearest can be unset), so a test builds one on the stack with the 6-arg ctor in src/engine/worldtypes.h - `Planetoid(name, DVec3 worldPos, Vector3 rotation, float scale, unsigned seed, float radius)` - e.g. the CaveGas suite's own pattern: `Planetoid body("unit", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 42u, 60000.0f)` (TEST(CaveGas, BlastSeenBurnsThePocketAndCounts) in cavegas.cpp's RAYLIBGAME_UNIT_TESTS block).

**Test pocket ids.** `CaveGas_TestAdd` (cavegas.cpp) overwrites the pocket's id with the literal base `0xF0000000u` plus the number of test pockets already added (no named constant), so after a `CaveGas_Reset` the first pocket added gets the base. The base sits above every seed-derived id (`CaveGas_PocketsNear` masks ids to 31 bits), and the seed test asserts real ids stay below it. The BlastSeen test repeats the literal, so change both if the base moves.

**Reset and helpers.** `CaveGas_Reset` clears the burnt pockets, the blast history, the test pockets, the near/flame caches and the stats. The anonymous namespace's `Burnt(id)` helper and the `testPockets` vector are reachable from the TESTs in the same file's test block - no header hook.

**A field for seed tests.** A test that builds a `PlanetField` sets `PlanetField::tIgnoreBake = true` before and sets it back to `false` after (not the previous value) (the PocketsComeFromTheSeedAndSitInCaveSpans pattern in cavegas.cpp).
