---
id: terrain.switch-rivers
title: River switches
kind: switch
area: terrain
topics: [switches, rivers, waterfalls]
sources: [src/engine/voxel.cpp:RiverCacheKey, src/engine/voxel.cpp:PlanetField::rivers, src/engine/voxel.cpp:PlanetField::elevation, src/engine/rivers.cpp, "#2523", "#2524", "#631", "#641", "#2525", "#2526", "#2876", "#1689"]
paths: [src/engine/voxel.cpp, src/engine/rivers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1689
status: draft
---
Default on, `=0` off:
- `RAYLIBGAME_RIVERS_BAKED`: load/store the `.rivers` file; 0 always builds (#2523).
- `RAYLIBGAME_RIVER_LEVELS_BAKE`, `RAYLIBGAME_RIVER_CORRIDOR_STORED`, `RAYLIBGAME_RIVER_STEPS`.
- `RAYLIBGAME_RIVER_FALL_CUT`: levels follow the cut valley (#631); 0 = before.
- `RAYLIBGAME_RIVER_FREEBOARD`: the low-bank rule (#2524).
- `RAYLIBGAME_RIVER_DETAIL_MASK`: fixed 20-140 m detail fade beside rivers.
- `RAYLIBGAME_FALL_POOL`, `RAYLIBGAME_RIVER_FALL_BOWL`, `RAYLIBGAME_FALL_ROCK`: plunge pools, rock at falls (#641).
- `RAYLIBGAME_RIVER_PROFILE`: grades levels toward base level by bed-rock erodibility; resistant-bed steps become waterfalls (#2525, PR #2876); needs `bedRock`.
- `RAYLIBGAME_STILL_WATER`: leading `0` gives the old pond/lake rule (#2526).

Default off, `=1` on: `RAYLIBGAME_RIVER_PERCHED_OLD`, `RAYLIBGAME_RIVERS_OLD` (no final drainage; bake key), `RAYLIBGAME_NO_RIVERS`, `RAYLIBGAME_RIVER_TIMING`, `RAYLIBGAME_LAKE_SPILL` (lake level = lowest rim ground over unfilled neighbours, #2526; read per call in `LakeSpillRule`, so tests setenv/unsetenv at runtime).

Eight mix into the river cache key (`RiverCacheKey`: FALL_CUT, PERCHED_OLD, STEPS, FALL_POOL, CORRIDOR_STORED, LEVELS_BAKE, RIVER_PROFILE, LAKE_SPILL - raw string, "-" when unset). `RIVER_FREEBOARD` and `RIVER_DETAIL_MASK` act in `elevation` only.
