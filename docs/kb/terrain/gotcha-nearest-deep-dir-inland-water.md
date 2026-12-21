---
id: terrain.gotcha-nearest-deep-dir-inland-water
title: nearestBiomeDir/nearestDeepDir can return inland water (#1937)
kind: gotcha
area: terrain
topics: [spawn, biomes, water]
sources: [src/engine/voxel.cpp:PlanetField::nearestDeepDir, src/engine/voxel.cpp:PlanetField::nearestBiomeDir, src/engine/voxel.cpp:PlanetField::inlandWaterNear, src/space/locate.cpp:Locate_Find, "#1937"]
paths: [src/engine/voxel.cpp, src/space/locate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 da2dbf0b kb-cards
status: draft
---
`PlanetField::nearestDeepDir` (src/engine/voxel.cpp:PlanetField::nearestDeepDir) samples 60000 random directions (`rng(11)`) for the closest passing `is(dir, elev)` with the same biome 200 m out on four sides. It has NO inland-water check: `inlandWaterNear` (src/engine/voxel.cpp:PlanetField::inlandWaterNear) is not called, so `nearestBiomeDir` (`gSpawnBiome`) and `Locate_Find`'s `biome:` branch (src/space/locate.cpp:Locate_Find) can return a lake or pond point - seed 42's nearest deep Jungle patch was inland water 322 m up (#1937).

Staging (2026-12-12): no inland-water skip; the #1937 fix is pending.
