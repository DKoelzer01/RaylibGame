---
id: terrain.switch-erosion-terrain-b
title: RAYLIBGAME_EROSION and RAYLIBGAME_TERRAIN_B
kind: switch
area: terrain
topics: [switches, erosion, worldgen]
sources: [src/space/main.cpp, src/engine/voxel.h:gErosionPrototype, src/engine/voxel.cpp:PlanetField::bakeErosion, src/engine/erosion.cpp:ErosionParamsKey, "#1988", "#1964", "#2529"]
paths: [src/space/main.cpp, src/engine/voxel.cpp, src/engine/erosion.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
- `RAYLIBGAME_EROSION=0`: the old noise terrain, no bake (`gErosionPrototype` false). Default: erosion on.
- `RAYLIBGAME_TERRAIN_B`: which cube faces use terrain v2 "option B". Default 6 = all faces. 0-5 = that one face
  (the prototype's A/B on one planet); -1 = option A everywhere.
- `RAYLIBGAME_3D=1`: the 3D band (overhang noise); off whenever erosion is on (`terrain.density-field`).
- `RAYLIBGAME_B_BREACH`: the deepest basin B breaches, default 8 m (a GUESS).

`TERRAIN_B` and `B_BREACH` are part of the bake's cache key: each value bakes and caches its own world (minutes).

Option B is the user's choice (decisions.md 2026-11-27, #1964). Option A and the old river paths remain only as A/B
switches; deleting them (#2529) waits for the user. Do not build on option A or treat a switch as a fallback.
