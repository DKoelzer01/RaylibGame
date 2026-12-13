---
id: terrain.spawn-dir
title: PlanetField::findSpawnDir: how the new-world start is picked
kind: subsystem
area: terrain
topics: [spawn, biomes, water]
sources: [src/engine/voxel.cpp:PlanetField::findSpawnDir, src/engine/voxel.cpp:PlanetField::nearestBiomeDir, src/engine/voxel.cpp:PlanetField::nearestVariantDir, src/engine/voxel.h:gSpawnPond, src/engine/voxel.h:gSpawnBiome, src/engine/voxel.h:gSpawnVariant, "#360", "#367", "#1977"]
paths: [src/engine/voxel.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 da2dbf0b kb-cards
status: draft
---
`PlanetField::findSpawnDir` (src/engine/voxel.cpp:PlanetField::findSpawnDir) picks the new-world start: it seeds `rng(seed ^ 0x5eedu)` and tries up to 4000 random directions in the temperate band (latitude 25-45 deg).

A candidate direction must pass all of:
- elevation 8-400 m (moons are excluded from this test);
- slope <= 0.05, taken from the height a few metres away in two tangent directions;
- Grass at the surface via `materialLod`;
- solid underfoot at depths 1 m, 3 m, 6 m and 12 m (caves and ravines carve the density, not the height map).

It keeps a running best score (flatter and lower ground wins; Forest or Meadow wins over other biomes) and
early-breaks at the first spot with slope < 0.01 in Forest or Meadow - in practice the first flat temperate spot.

Then three env overrides apply in this order:
1. `gSpawnPond`: the nearest pond rim within 6 km at 24 m steps, then 20 km at 60 m steps (#360/#367; `RAYLIBGAME_POND_CENTRE` gives the pond centre).
2. `gSpawnBiome`: `PlanetField::nearestBiomeDir` (src/engine/voxel.cpp:PlanetField::nearestBiomeDir).
3. `gSpawnVariant`: `PlanetField::nearestVariantDir` (src/engine/voxel.cpp:PlanetField::nearestVariantDir, #1977).
