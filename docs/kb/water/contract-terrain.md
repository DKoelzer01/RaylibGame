---
id: water.contract-terrain
title: "Water and terrain: edits in, density read, lava crust out"
kind: contract
area: water
areas: [water, terrain]
topics: [terrain, edits, classification, parts]
sources: [src/engine/fluid.h:Fluid::OnTerrainEdit, src/engine/world.cpp:ApplyTerrainEdits, src/engine/fluid.cpp:Classify, src/engine/fluid.cpp:CrustLava, src/engine/fluid.cpp:UpdatePartSnaps, src/engine/fluid.h:Fluid::GeneratedWaterValid, src/engine/voxel.cpp:PlanetField::waterSourceAt, "#391", "#1772", "#1774", "#2516"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h, src/engine/world.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893-g1
status: reviewed
---
**Terrain promises water:**
- Edit batches applied by `ApplyTerrainEdits` or `PublishTerrainFold` (world.cpp) call
  `Fluid::OnTerrainEdit(body, localCentre, radius, adds)`, with `adds = !carve && strength > 0`, for every
  max(1, count/64)-th edit (every edit under 128; 64-96 calls from 128 up). Do not assume a call per stroke.
  `Region_Install` (multiplayer sync) does not call it. A new edit path that skips it leaves water standing in rock
  or a dry hole beside a river.
- `PlanetField::waterSourceAt(dir)` and `seaLevelRadius()` are safe on workers (Classify runs in parallel). River
  levels from `waterSourceAt` follow the live river flow (#656).
- The planet field and its edit list can be snapshotted per tick (`refs`: the edit list is copied on write).

**Water promises terrain:**
- `OnTerrainEdit` only queues a command: cheap, any number per frame. A step job applies it and queues the bricks it
  reaches for reclassification, a limited number a step (`InitPace`). They keep their water as far as it still fits
  (`keepFill`; with `adds`, what no longer fits is moved into open cells beside and above, and what finds no room in reach is dropped and counted in the ledger's `displaced`, #3394); source cells reset to
  their generated level.
- Bodies whose field is not a `PlanetField` are ignored (no fluid there).
- Solid = terrain density at or over `ISO_LEVEL` **or** a build part (`UpdatePartSnaps`, #391, #1772): parts dam water.
- Water changes terrain in one place only: `CrustLava` turns a lava cell beside water into ground through
  `ApplyTerrainEdits` (main thread, at most 24 cells every 20 fluid ticks, 0.5 s at 40 Hz).
- `Fluid::GeneratedWaterValid(body, local)` (thread-safe; readers: farming, animals, the map) is false where a
  simulated cell holds no water (drained, solid, or another fluid) and true where the point is not simulated.

**Shared ground:** river and lake geometry (`RiverNetwork`, the erosion bake, fall pools, pond ids) is Terrain's;
its levels are Water's input. A change to lake or pond ids or pool depths touches both (#2516 in decisions.md).
Ruled, but no code for it found: grass that stays under water turns to dirt (#1774, decisions.md).

Do not: call `Classify` or touch bricks from terrain code; edit terrain from the step job (worker thread).
