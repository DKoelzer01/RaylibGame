---
id: terrain.erosion-bake
title: The erosion bake
kind: subsystem
area: terrain
topics: [erosion, bake, worldgen, determinism]
sources: [src/engine/erosion.h:PlanetErosion, src/engine/erosion.h:ErosionParams, src/engine/voxel.cpp:PlanetField::bakeErosion, src/engine/world.cpp:generateWorld, src/engine/detmath.h, "docs/notes/architecture.md#Erosion", "#1884", "#1964", "#1967", "#1988", "#1990", "#2039", src/engine/erosion.cpp:PlanetErosion::build, src/engine/erosion.h:StrataFn, "decisions.md 2026-12-25"]
paths: [src/engine/erosion.h, src/engine/erosion.cpp, src/engine/voxel.cpp, src/engine/canyons.cpp, src/engine/strata.cpp]
confidence: code-verified
supersedes: [terrain.invariant-bake-before-share]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**Going forward (user, 2026-12-25):** a new multi-pass bake replaces this one (100 m is not fixed); the current bake, below, is a reference and is not optimised further. Build nothing new the old way: no landform added at run time.
Ruling: docs/notes/decisions.md "Terrain: every landform comes out of one bake, in several passes"; plan: `claude-media/notes/terrain/2026-12-25-bake-plan.md`.

`PlanetErosion` erodes a planet-wide height grid once per world: stream-power erosion with flooding of depressions,
talus, a hillslope term, glacial and wind terms, then finer grids per cube face. `PlanetField::elevation` reads the
result through `heightAt(dir, footprint)`.

**When.** `src/engine/world.cpp:generateWorld` starts `field->bakeErosion(cache)` on a thread for each body whose
profile has erosion and is not airless (`gErosionPrototype && wp.erosion && !wp.airless && field->gen.erosion`) while the main thread draws the loading screen
(`gWorldGenWait`: "Shaping the world (erosion)" for a real bake, "Loading the world's terrain" for a cache read). A
bake takes minutes: a joining client's own bake 284 s (#2261), over 3 minutes on the user's laptop (#1914).

**Invariant: the field is finished before workers see it.** `bakeErosion` runs once, on that one thread (the comment
in `voxel.h` saying "on the main thread" is stale), and `generateWorld` assigns `p->field` only after the thread has
joined. After that the field is read by many workers and treated as immutable. Lazily built parts have their own
guards: the river network under `std::call_once`, grid nodes and cave cells in sharded, locked caches. New lazy state
on `PlanetField` needs the same, and must give the same value whichever thread computes it first. The thread-locals
`tIgnoreBake` and `tBakeInput` are per thread on purpose; set and reset them in one scope.

**Inputs.** `bakeErosion` builds the starting ground with `tBakeInput` set (the noise land), grades canyons, and gives
the bake a rock column per cell (`bakeStrataColumn`: hardness, per-biome multipliers). `ErosionParams` defaults: cell
100 m, 400 steps, k 0.01, m 0.5, uplift 2.0, hillslope 15 (the user's value, not 40; #1884), refine 2 with 100 steps, glacial line
900 m, `bFace` 6, `coarseDt` 4.0.

**Option B** (terrain v2, the default: `bFace` 6 = all faces): a 100 m bake with valleys cut at runtime
(`PlanetErosion::valleyCut`, `valleyShape`), basins up to 8 m deep breached (`RAYLIBGAME_B_BREACH`), ponds from the
50 m routing's small closed basins (#2039). `RAYLIBGAME_TERRAIN_B=-1` is option A; 0-5 bakes B on one face.

**Outputs.** Heights (coarse and fine, int16), the final drainage (`flowReceiver`, `flowArea`, `filledCells`; rivers
are built from it), ponds (`ponds()`, trimmed per biome variant by `keepPonds`), bake fields for the biome choice
(`fieldsAt`: drainage, wetness, slope, erosion), and `hash()`.

**Pond list order** (`build`): face ponds, then `routeFinal` appends option B ponds, then `pondKeep` trims (#2526),
then `computeHash`. A pond filter goes after `routeFinal` and before the hash (else it misses option B ponds, or the
saved cache fails its load, #2300); the stage-hash and option B log counts are pre-filter.

**`StrataFn`** is a `std::function`: with a `const StrataFn&`, test `!strata` and call `strata(dir, h)`.
`(*strata)(...)` compiles only where it is a pointer (`SetRock`).

**Determinism.** The same input must give the same grids on every platform and thread count: the hash is part of the
multiplayer world check. Transcendental maths on the bake path goes through `src/engine/detmath.h` (`det::`), because
glibc and MinGW libm differ in the last bit (#1967). See `terrain.invariant-bake-deterministic`.

Any change to the bake's result needs a new `kErosionBakeVersion` (`terrain.invariant-bake-version`). Tuning env
switches: `terrain.switch-bake-tuning`. The cache: `terrain.bake-cache`.
