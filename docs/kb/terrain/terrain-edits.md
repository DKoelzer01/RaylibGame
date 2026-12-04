---
id: terrain.terrain-edits
title: Terrain edits (the delta lattice)
kind: subsystem
area: terrain
topics: [edits, digging, saves, remesh]
sources: [src/engine/terraindeltas.h:TerrainDeltas, src/engine/terraindeltas.h:TerrainDeltasBuilder, src/engine/voxel.h:TerrainEdit, src/engine/world.cpp:ApplyTerrainEdits, src/engine/world.cpp:AfterTerrainEdits, src/engine/world.cpp:SaveRegionsFor]
paths: [src/engine/terraindeltas.h, src/engine/terraindeltas.cpp, src/engine/world.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: [terrain.invariant-edits-stop-at-mantle]
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
The generated terrain is never stored; edits are. An edit adds a signed value to the density on a lattice at one-voxel
spacing (0.25 m).

**Storage** (`src/engine/terraindeltas.h`): chunks of 32^3 values (`kDeltaChunk`), 16 chunks per region axis
(`kRegionChunks`). A value is an int16 in steps of 1/64 density (`kDeltaStep`). `DeltaChunk` is sparse (4^3 bricks)
with an optional dense material array (`mats`; `kMatState` 0x80 marks placed material, see `MatOf`, `MatPlaced`).
`TerrainDeltas` is an **immutable snapshot** shared with the worker threads: `sample(p)` (trilinear), `at`,
`materialAt`, `placedAt`, `chunksIn`. `TerrainDeltasBuilder::apply` makes the next snapshot; untouched chunks are
shared.

**An edit** is a `TerrainEdit`: center, radius, strength, and flags carve, softOnly, fill, paint, unfill, till, or a
box (`box`, axes `ax/ay/az`, `half`).

**Applying** (`src/engine/world.cpp:ApplyTerrainEdits`, main thread): each edit is folded by the builder, the new
snapshot replaces `p.edits`, the regions are marked dirty, then `AfterTerrainEdits`:
- remeshes every existing node the strokes reach (margin = radius + 1 stride + 1, or 3 strides on levels > 0) at
  edit priority (negative, so before any view build);
- tells the trees (`p.trees->onEdits`);
- calls `Fluid::OnTerrainEdit` for a sample of the batch: every `max(1, count/64)`-th edit, so every edit only in
  batches under 128 (`terrain.contract-water`).
Large folds can run off the main thread (`FoldTerrainEditsAsync`, `PublishTerrainFold`).

**Invariant: edits never reach the mantle.** `PlanetField::mantleRadius` is 98.5% of the radius (1.5% below sea
level). `PlanetField::editable(p)` is false at or below it, and folding skips every sample the field refuses. Why: the
LOD skips nodes wholly inside `minRadius()` (mantle radius - 1 m) and nothing is generated below; a hole there would
open into nothing. Caves and connectors stop above the mantle (unit test `Voxel.CaveBandNetworksKeepToTheirDepths`;
`caves/walk-to-mantle` walks to within 40 m of it). New carving features (structures, alcoves) check `editable` or the
mantle radius; never hard-code a depth.

**Saves.** Region files are written with magic `RGN5`; older region files are skipped on load (`ReadRegion`)
(`terrain.contract-saves`).

Unit tests: suite `TerrainDeltas` in `src/engine/terraindeltas.cpp` (for example `SphereCarveAndFillAreExact`,
`EditsMakeNewSnapshotsAndShareUntouchedChunks`). Scenarios: `terrain/place-dig-back`, `terrain/rmb-ground-only`,
`terrain/mine-fragment-yield`.

What not to do: never mutate a published `TerrainDeltas` (workers are reading it); never change `kDeltaChunk`,
`kDeltaStep` or the lattice spacing without a save format change. Digging next to water: `water.gotcha-dig-beside-river`.
