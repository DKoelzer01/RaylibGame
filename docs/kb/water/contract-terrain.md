---
id: water.contract-terrain
title: Water and terrain: edits in, density read, lava crust out
kind: contract
area: water
areas: [water, terrain]
topics: [terrain, edits, classification, parts]
sources: [src/engine/fluid.h:Fluid::OnTerrainEdit, src/engine/world.cpp:ApplyTerrainEdits, src/engine/fluid.cpp:Classify, src/engine/fluid.cpp:CrustLava, src/engine/fluid.cpp:UpdatePartSnaps, src/engine/fluid.h:Fluid::GeneratedWaterValid, src/engine/voxel.cpp:PlanetField::waterSourceAt, "#391", "#1772", "#1774", "#2516"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h, src/engine/world.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
**Terrain promises water:**
- Every terrain edit calls `Fluid::OnTerrainEdit(body, localCentre, radius, adds)` from `ApplyTerrainEdits`
  (world.cpp), with `adds = !carve && strength > 0`, but for a large batch only for every max(1, count/64)-th edit (every edit under 128 edits; about 64-127 calls above that; unverified against staging, proposal #3). Do not assume a call per stroke. A new edit path that skips it leaves water standing in rock or a
  dry hole beside a river.
- `PlanetField::waterSourceAt(dir)` and `seaLevelRadius()` are pure and safe on workers (Classify runs in parallel).
- The planet field and its edit list can be snapshotted per tick (`refs`: the edit list is copied on write).

**Water promises terrain:**
- `OnTerrainEdit` only queues a command: cheap, main thread, any number per frame. Bricks under the edit are
  reclassified at the next step and keep their fill (`keepFill`).
- Bodies whose field is not a `PlanetField` are ignored (no fluid there).
- Solid = terrain density at or over `ISO_LEVEL` **or** a build part (`UpdatePartSnaps`, #391, #1772): parts dam water.
- Water changes terrain in one place only: `CrustLava` turns a lava cell beside water into ground through
  `ApplyTerrainEdits` (main thread, at most 24 cells per 0.5 s).
- `Fluid::GeneratedWaterValid(body, local)` (thread-safe) tells readers of generated water (farming, animals, the map) whether the water at a point
  is real or under a roof.

**Shared ground:** river and lake geometry (`RiverNetwork`, the erosion bake, fall pools, pond ids) is Terrain's;
its levels are Water's input. A change to lake or pond ids or pool depths touches both (#2516 in decisions.md). Grass
under water turns to dirt (#1774).

Do not: call `Classify` or touch bricks from terrain code; edit terrain from the step job (worker thread).
