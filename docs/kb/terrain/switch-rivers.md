---
id: terrain.switch-rivers
title: River switches
kind: switch
area: terrain
topics: [switches, rivers, waterfalls]
sources: [src/engine/voxel.cpp:RiverCacheKey, src/engine/voxel.cpp:PlanetField::rivers, src/engine/voxel.cpp:PlanetField::elevation, src/engine/rivers.cpp, "#2523", "#2524", "#631", "#641", "#2525"]
paths: [src/engine/voxel.cpp, src/engine/rivers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: reviewed
---
Default on, off with `=0`:
- `RAYLIBGAME_RIVERS_BAKED`: load or store the `.rivers` file; 0 always builds (#2523).
- `RAYLIBGAME_RIVER_LEVELS_BAKE`, `RAYLIBGAME_RIVER_CORRIDOR_STORED`, `RAYLIBGAME_RIVER_STEPS`.
- `RAYLIBGAME_RIVER_FALL_CUT`: levels follow the cut valley (#631); 0 = before.
- `RAYLIBGAME_RIVER_FREEBOARD`: the low-bank rule (#2524).
- `RAYLIBGAME_RIVER_DETAIL_MASK`: 0 = a fixed 20-140 m detail fade beside rivers.
- `RAYLIBGAME_FALL_POOL`, `RAYLIBGAME_RIVER_FALL_BOWL`, `RAYLIBGAME_FALL_ROCK`: plunge pools and rock at falls (#641).

Default off, on with `=1`: `RAYLIBGAME_RIVER_PERCHED_OLD`, `RAYLIBGAME_RIVERS_OLD` (no final drainage pass; part of
the bake key), `RAYLIBGAME_RIVER_COARSE` (coarse meshes keep river water over the ground, #5817; `elevation` only,
which samples take water is unchanged), `RAYLIBGAME_NO_RIVERS` (profiling: no rivers or lakes), `RAYLIBGAME_RIVER_TIMING` (prints build times),
`RAYLIBGAME_LAKE_SPILL` (lake level = the lowest rim ground over unfilled neighbours instead of the highest fill,
#2526 step 5c; read per call at network build in `LakeSpillRule`, so tests setenv/unsetenv at runtime). Bake-time
only: no fluid sim file reads it (FluidSimSwitchAudit scans only fluid.cpp, fluidkernel.cpp, fluidkernel.h), so a
FluidCpu brick rig cannot exercise it; A/B it by building RiverNetwork twice with the env set and unset around each
build.

Eight of them are mixed into the river cache key (`RiverCacheKey`: FALL_CUT,
PERCHED_OLD, STEPS, FALL_POOL, CORRIDOR_STORED, LEVELS_BAKE, PROFILE, LAKE_SPILL - raw string, "-" when unset), so those A/B runs store their own network. `RIVER_FREEBOARD` and `RIVER_DETAIL_MASK`
act in `elevation` only.

On staging since #2526: `RAYLIBGAME_STILL_WATER` (default on; a leading `0` gives the old pond/lake rule; read in
rivers.cpp and voxel.cpp). `RAYLIBGAME_RIVER_PROFILE`: the long profile by rock hardness (#2525); on by default, 0 = A/B off (`src/engine/rivers.cpp`).
