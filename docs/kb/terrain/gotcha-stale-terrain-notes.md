---
id: terrain.gotcha-stale-terrain-notes
title: Notes and comments that no longer match the terrain code
kind: gotcha
area: terrain
topics: [docs, stale, comments]
sources: [src/engine/erosion.cpp:PlanetErosion::save, src/engine/voxel.h:kGpuCaveSegsMax, src/engine/world.cpp:ReadRegion, src/engine/rivers.h, resources/compute/terrain_density.comp, "docs/notes/architecture.md", src/engine/rivers.cpp, src/engine/voxel.cpp:RiverCacheKey, "#1697", "#2876"]
paths: [docs/notes/architecture.md, src/engine/erosion.h, src/engine/voxel.h, src/engine/rivers.h, src/engine/world.cpp, docs/kb/terrain/river-network.md, src/engine/rivers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1697
status: draft
---
Checked against staging b5be3c6c; the code is right in each case.

- Bake cache magic: architecture.md and a comment in `erosion.h` say `ERO6`; the file is `ERO9`.
- Cave segments per GPU block: architecture.md says 32 (unverified); `kGpuCaveSegsMax` is 256.
- architecture.md names `PlanetField::claimPond`: no such symbol.
- Comments in `world.cpp` mention `RGN3`; only `RGN5` is written and loaded.
- `voxel.h`: `RAYLIBGAME_CAVES=0` "the default" (graph caves are the default); `bakeErosion` "on the main
  thread" (it runs on its own thread); `DENSITY_GRADIENT` "per voxel" (applied per metre);
  `gTerrain3D = true` (the game turns it off, `terrain.density-field`).
- `rivers.h`'s opening comment (420 m cells) describes the old network; rivers are bake-native on 50 m cells.
- `terrain_density.comp`: "5 per segment" (6 vec4), second grid vec4 "unused" (x = river weight).
- `river-network.md` still calls the rock-hardness profile open work (`PR #2876`, dated 2026-12-04); the
  profile and `RAYLIBGAME_STILL_WATER` are read in `src/engine/rivers.cpp`.
