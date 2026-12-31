---
id: space.gotcha-planetoid-edits-in-unit-tests
title: Planetoid always has edits; ApplyTerrainEdit works on a bare Planetoid in unit tests
kind: gotcha
area: space
topics: [terrain, edits, tests]
sources: [src/engine/world.cpp:ApplyTerrainEdits, src/engine/world.cpp:PublishTerrainFold, src/engine/world.cpp:Region_Install, src/engine/player.cpp, src/engine/fluid.cpp:Fluid::OnTerrainEdit, "#3438"]
paths: [src/engine/world.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-s2
status: draft
---
- Every `Planetoid` constructor (`src/engine/world.cpp`) sets `edits = std::make_shared<TerrainDeltas>()`, so `body->edits` is
  never null. Recorded edits (an `EditRecord` in `p.editLog`) come from
  `ApplyTerrainEdits`, `PublishTerrainFold` (the async fold) and `Region_Install`; each swaps the pointer
  (`p.edits = b.finish()` or the fold's result). Unrecorded paths (world load, ring promote, `NetClient_LoadCache`, a bench
  in main.cpp; see the comment above `PlayerCollideCacheTest.UnrecordedPointerChangeDropsAll` in player.cpp) replace
  terrain without an `EditRecord`. Code that must tell "no new records" from "terrain changed" compares the `edits` pointer; a unit test
  simulates an unrecorded swap with `body->edits = std::make_shared<TerrainDeltas>()`.
- `ApplyTerrainEdit` can be called on a directly constructed `Planetoid` with no Scene: `AfterTerrainEdits` loops `p.nodes`
  (empty), guards `p.trees` (null) and calls `Fluid::OnTerrainEdit`, which returns early unless the body's field is a
  `PlanetField`; `WorldTime()` is safe without a running world. A `Planetoid` with the default `PlanetoidField` passes through.
