---
id: space.recipe-cavegas-unit-tests
title: Cave-gas unit tests: a stack-built Planetoid, test pockets, the Burnt helper
kind: recipe
area: space
topics: [tests, cave-gas, planetoid]
sources: [src/space/cavegas.cpp:CaveGas_TestAdd, src/space/cavegas.h:CaveGas_BlastSeen, src/engine/worldtypes.h:Planetoid, "#3907"]
paths: [src/space/cavegas.cpp, src/space/cavegas.h, src/engine/worldtypes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Space
status: draft
---
**Recipe.** A `Planetoid` constructs on the stack for cave-gas tests with the six-argument constructor (name, world position, rotation, scale, seed, radius — src/engine/worldtypes.h): `Planetoid body("unit", DVec3{0, 0, 0}, Vector3{0, 0, 0}, 1.0f, 42u, 60000.0f);` (the pattern of the existing `TEST(CaveGas, BlastSeenBurnsThePocketAndCounts)`, src/space/cavegas.cpp). No world or Scene is needed.

**Test pockets.** `CaveGas_TestAdd(body, p)` copies the pocket and gives it an id from the fixed test base in that function (above every real pocket id; an existing test asserts real ids stay below it), then clears the body's gas cache. The anonymous-namespace helper `Burnt(id)` (src/space/cavegas.cpp) is callable directly from the file's unit-test block. `CaveGas_Reset()` clears burnt pockets and the stats; `CaveGas_Stats().blasts` counts blasts. `CaveGas_BlastSeen(body, pocketId, centre, radius)` (src/space/cavegas.h) is the host-side blast entry. Related: space.gotcha-planetoid-edits-in-unit-tests.
