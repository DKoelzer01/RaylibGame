---
id: terrain.switch-rivers
title: River switches
kind: switch
area: terrain
topics: [switches, rivers, waterfalls]
sources: [src/engine/voxel.cpp:RiverCacheKey, src/engine/voxel.cpp:PlanetField::rivers, src/engine/voxel.cpp:PlanetField::elevation, src/engine/rivers.cpp, "#2523", "#2524", "#631", "#641"]
paths: [src/engine/voxel.cpp, src/engine/rivers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Default on, off with `=0`:
- `RAYLIBGAME_RIVERS_BAKED`: load or store the `.rivers` file; 0 always builds (#2523).
- `RAYLIBGAME_RIVER_LEVELS_BAKE`, `RAYLIBGAME_RIVER_CORRIDOR_STORED`, `RAYLIBGAME_RIVER_STEPS`.
- `RAYLIBGAME_RIVER_FALL_CUT`: levels follow the cut valley (#631); 0 = before.
- `RAYLIBGAME_RIVER_FREEBOARD`: the low-bank rule (#2524).
- `RAYLIBGAME_RIVER_DETAIL_MASK`: 0 = a fixed 20-140 m detail fade beside rivers.
- `RAYLIBGAME_FALL_POOL`, `RAYLIBGAME_RIVER_FALL_BOWL`, `RAYLIBGAME_FALL_ROCK`: plunge pools and rock at falls (#641).

Default off, on with `=1`: `RAYLIBGAME_RIVER_PERCHED_OLD`, `RAYLIBGAME_RIVERS_OLD` (no final drainage pass; part of
the bake key), `RAYLIBGAME_NO_RIVERS` (profiling: no rivers or lakes), `RAYLIBGAME_RIVER_TIMING` (prints build times).

Six of them are mixed into the river cache key (`RiverCacheKey`: FALL_CUT, PERCHED_OLD, STEPS, FALL_POOL,
CORRIDOR_STORED, LEVELS_BAKE), so those A/B runs store their own network. `RIVER_FREEBOARD` and `RIVER_DETAIL_MASK`
act in `elevation` only.

Not on staging: `RAYLIBGAME_RIVER_PROFILE` (PR #2876, open), `RAYLIBGAME_STILL_WATER` (`terrain.state`).
