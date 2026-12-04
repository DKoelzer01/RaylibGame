---
id: terrain.switch-bake-tuning
title: Bake tuning env values
kind: switch
area: terrain
topics: [erosion, bake, env, switches]
sources: [src/engine/voxel.cpp:PlanetField::bakeErosion, src/engine/erosion.h:ErosionParams, src/engine/erosion.cpp:ErosionParamsKey, src/space/main.cpp, "#1884"]
paths: [src/engine/voxel.cpp, src/engine/erosion.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
`PlanetField::bakeErosion` reads values that override `ErosionParams`: `RAYLIBGAME_EROSION_K`, `_STEPS`,
`_CELL`, `_UPLIFT`, `_START`, `_HILLSLOPE`, `_DT`, `_RANDOM`, `_REFINE`, `_REFINE_STEPS` (all with the
`RAYLIBGAME_EROSION` prefix), `RAYLIBGAME_GLACIAL`, `RAYLIBGAME_GLACIAL_LINE`, `RAYLIBGAME_WIND`,
`RAYLIBGAME_BAKE_BIOME` (default on), `RAYLIBGAME_CANYON_GRADE=0`, `RAYLIBGAME_SWAMP_BAKE=0`.
`RAYLIBGAME_BAKE_THREADS` sets the thread count (it must not change the result).

Strata switches in `src/space/main.cpp` (default on; once set, on only with `1`): `RAYLIBGAME_FOLDS`,
`RAYLIBGAME_STRATA_BEDS`, `RAYLIBGAME_STRATA_CLIMATE`, `RAYLIBGAME_STRATA_DEEP`.

The values that change the result are in the cache key (`terrain.bake-cache`; `STRATA_DEEP` is not), so a tuning
run bakes its own file.

Debugging: `RAYLIBGAME_BAKE_STAGE_HASH=1` prints a hash per stage.

These are for experiments. A value that should ship becomes a new default in `ErosionParams` plus a bake version
bump. The shipped hillslope (15, not 40) is the user's ruling (#1884).
