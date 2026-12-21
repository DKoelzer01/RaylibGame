---
id: terrain.contract-nearest-deep-dir-delegates
title: nearestBiomeDir/nearestVariantDir: thin delegates to nearestDeepDir
kind: contract
area: terrain
topics: [spawn, biomes]
sources: [src/engine/voxel.cpp:PlanetField::nearestBiomeDir, src/engine/voxel.cpp:PlanetField::nearestVariantDir, src/engine/voxel.cpp:PlanetField::nearestDeepDir]
paths: [src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 da2dbf0b kb-cards
status: draft
---
`PlanetField::nearestBiomeDir` (src/engine/voxel.cpp:PlanetField::nearestBiomeDir) and `PlanetField::nearestVariantDir` (src/engine/voxel.cpp:PlanetField::nearestVariantDir) are one-line predicate delegates to `nearestDeepDir(home, pred)` (biomeAt(d, e) == b, or the variant check), searching 60000 directions (`rng(11)`) for the closest with dot(d, home) > best, elevation >= 6 m, `is(d, e)`, deep patch within 200 m on 4 sides.

Consequence: a candidate-filter change in `nearestDeepDir` affects BOTH callers - no per-biome filter.
