---
id: terrain.gotcha-nearest-deep-dir-inland-water
title: nearestDeepDir skips inland water since #1937
kind: gotcha
area: terrain
topics: [spawn, biomes, water]
sources: [tests/scenarios/world_stones.cpp, src/engine/voxel.cpp:PlanetField::nearestDeepDir, src/engine/voxel.cpp:PlanetField::nearestBiomeDir, src/engine/voxel.cpp:PlanetField::inlandWaterNear, src/space/locate.cpp:Locate_Find, "#1937"]
paths: [src/engine/voxel.cpp, src/space/locate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-review-3893
status: draft
---
`PlanetField::nearestDeepDir` (src/engine/voxel.cpp:PlanetField::nearestDeepDir) samples 60000 random directions
(`rng(11)`) for the closest passing `is(dir, elev)` with the same biome 200 m out on four sides, and skips candidates on
inland water (`inlandWaterNear(d, 0)`). Its callers (`nearestBiomeDir`, `nearestVariantDir`, `Locate_Find`'s `biome:`
branch) therefore do not return a lake or pond point. Before #1937 they could (seed 42's nearest deep Jungle patch was
inland water 322 m up). Guard: `world/stones-per-biome` checks "<Biome> patch is not inland water".
