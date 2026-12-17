---
id: terrain.invariant-density-null-deltas
title: "DensityField::density accepts null deltas: gameplay modules sample terrain without a Planetoid"
kind: invariant
area: terrain
topics: [density, terrain-edits, cutloose]
sources: [src/engine/voxel.h:DensityField::density, src/engine/voxel.cpp:DensityField::density, src/engine/cutloose.cpp:CutLoose_AfterCarve, src/engine/terraintool.cpp:CheckOreVein, "#215"]
paths: [src/engine/voxel.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-16 6cc15292 lw23-kb-card-1325
status: draft
---
`DensityField::density(Vector3 p, const TerrainDeltas* deltas, float footprint = 0.0f)` (voxel.h, public) is
null-safe: voxel.cpp implements it as `base + deltas->sample(p)` when deltas is non-null, and base alone when
it is null (base = `baseDensityLod(p, footprint)` when footprint > 0, otherwise `baseDensity(p)`).

Gameplay modules can therefore sample terrain from a `DensityField` plus an optional delta snapshot, without
a Planetoid, world or save in reach: `CutLoose_AfterCarve` (src/engine/cutloose.cpp) takes
`const DensityField&` and `const TerrainDeltas*` and classifies each grid cell with
`field.density(pos, deltas) >= ISO_LEVEL` (`ISO_LEVEL` = 0.5f, voxel.h); `CheckOreVein`
(src/engine/terraintool.cpp) uses the same null pattern, `p.edits ? p.edits->sample(...) : 0.0f`.

A unit test can pass a small `DensityField` subclass and null deltas (`CutLooseTestField`,
src/engine/cutloose.cpp); see `terrain.recipe-test-deltas-no-world` for building real deltas. If `density`
dereferenced `deltas` unconditionally, those callers and tests would crash.
