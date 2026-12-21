---
id: space.gotcha-planetoid-edits-in-unit-tests
title: Planetoid always has edits; ApplyTerrainEdit works on a bare Planetoid in unit tests
kind: gotcha
area: space
topics: [terrain, edits, tests]
sources: [src/engine/world.cpp:ApplyTerrainEdits, src/engine/fluid.cpp:Fluid::OnTerrainEdit, "#3438"]
paths: [src/engine/world.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
- Every `Planetoid` constructor (`src/engine/world.cpp`) sets `edits = std::make_shared<TerrainDeltas>()`, so `body->edits` is
  never null. Recorded edits go through `ApplyTerrainEdits`, which swaps the pointer (`p.edits = b.finish()`); unrecorded paths
  (world load, ring promote/demote, `NetClient_LoadCache`, the #768 determinism bench; list in #3438) replace terrain without
  an `EditRecord`. Code that must tell "no new records" from "terrain changed" compares the `edits` pointer; a unit test
  simulates an unrecorded swap with `body->edits = std::make_shared<TerrainDeltas>()`.
- `ApplyTerrainEdit` can be called on a directly constructed `Planetoid` with no Scene: `AfterTerrainEdits` loops `p.nodes`
  (empty), guards `p.trees` (null) and calls `Fluid::OnTerrainEdit`, which returns early unless the body's field is a
  `PlanetField`; `WorldTime()` is safe without a running world. A `Planetoid` with the default `PlanetoidField` passes through.
