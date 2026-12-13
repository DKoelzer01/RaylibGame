---
id: terrain.invariant-deltas-sample-zero
title: TerrainDeltas::sample is exactly 0.0f where no chunk overlaps, and costs 8 hash finds per call
kind: invariant
area: terrain
topics: [terrain-edits, deltas, density, performance]
sources: [src/engine/terraindeltas.cpp:TerrainDeltas::sample, src/engine/terraindeltas.cpp:TerrainDeltas::at, src/engine/terraindeltas.h:TerrainDeltas::chunksIn, src/engine/voxel.cpp:DensityField::density, "#3618"]
paths: [src/engine/terraindeltas.cpp, src/engine/terraindeltas.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
`TerrainDeltas::sample` returns `0.0f` early only when `chunks.empty()`. Otherwise it blends trilinearly from 8 `at()` calls, each a `FloorDiv`, `KeyOf` and `unordered_map` find on the chunk map (`kDeltaChunk` = 32 lattice samples per chunk edge). Where no stored chunk covers the point's lattice cell, every `at()` misses and returns 0.0f, so `sample` is exactly 0.0f and `base + sample == base` bit for bit (density is never -0.0).

Consequence: a caller that samples many points in a small box (fluid `Classify`: 4096 per surface brick) may skip `sample` entirely where no edit chunk overlaps the box, bit-identically. `TerrainDeltas::chunksIn(lo, hi, out)` already answers "which chunks overlap a body-local box". `chunks` is public, so no header change is needed for the test.

Cost: with chunks anywhere in the world, every `sample` pays 8 finds even far from the edits. A direct-indexed chunk table would be bit-identical (same 8 values, same lerp order).

**Not:** do not skip `sample` by distance heuristics; use the overlap query, or the skip is not exact.
