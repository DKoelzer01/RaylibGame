---
id: terrain.bake-cache
title: The bake cache and the river sidecar
kind: subsystem
area: terrain
topics: [erosion, cache, saves, rivers]
sources: [src/engine/erosion.cpp:PlanetErosion::save, src/engine/erosion.cpp:ErosionParamsKey, src/engine/voxel.cpp:PlanetField::bakeErosion, src/engine/voxel.cpp:RiverCacheKey, src/engine/voxel.cpp:PlanetField::rivers, src/engine/rivers.cpp:kRiverMagic, src/engine/world.cpp:SharedBake_Before, "#2261", "#2300", "#2371", "#2523", "#619", src/engine/erosion.cpp:ReadPieces]
paths: [src/engine/erosion.cpp, src/engine/erosion.h, src/engine/voxel.cpp, src/engine/rivers.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**The bake file** (`ErosionCachePath()`, normally `<save>.erosion`). Magic `ERO9`. Holds the params key, grid sizes,
radius, seed, the hash, heights (delta-coded, deflated in pieces), ponds, the final drainage, the cut grid and the cliff-band field.
`PlanetErosion::save` writes a temp file with a per-writer suffix and renames it; an aborted bake is never saved.

`PlanetErosion::load(path, radius, seed, key)` refuses a file with another format, another key or another seed;
`bakeErosion` then logs "no usable bake cache at ... (reason): baking" and bakes.

**Pieces.** `WritePieces(f, raw)` / `bool ReadPieces(f, out, total)` are global (declared in `erosion.h`), so a unit
test can call them on a `FILE*` it wrote itself; the river sidecar body uses them too. `ReadPieces` sizes `out` to
`total` first: after a refused read `out` is not empty.

**The key**, `ErosionParamsKey(p)`: FNV-1a over `kErosionBakeVersion`, the `ErosionParams` values (cell, k, m, uplift, talus, glacial, start, wind,
hillslope, coarseDt, steps, floodEvery, refine, margin, randomReceivers), the world's generation settings
(`landKey`), the biome key, and markers for A/B switches that change the result
(`RAYLIBGAME_FOLDS=0`, `RAYLIBGAME_STRATA_BEDS=0`, `RAYLIBGAME_STRATA_CLIMATE=0`, `RAYLIBGAME_RIVERS_OLD=1`, the B
face and `RAYLIBGAME_B_BREACH`, `RAYLIBGAME_CANYON_GRADE=0`, `RAYLIBGAME_SWAMP_BAKE=0`, `RAYLIBGAME_CLIFF_FIELD=0`). `RAYLIBGAME_STRATA_DEEP` is not in the key. So an A/B run bakes and
caches its own world; it does not reuse the default's file.

**The river sidecar** (`<bake>.rivers`, #2523). Magic `RIV3`. `PlanetField::rivers()` loads it on first use when its
key matches, else builds the network and stores it. The key (`RiverCacheKey`) mixes the bake's hash, the river
parameters, the river env switches (`terrain.switch-rivers`) and a fingerprint of the runtime functions the build samples at 256 fixed
directions. The file also carries `rivers.cpp`'s build stamp (`__DATE__ __TIME__`): a rebuilt `rivers.cpp` builds the
network once more. It prints `rivers: network <loaded|built and stored|built>, content <hash>` on stdout.
`RAYLIBGAME_RIVERS_BAKED=0` always builds.

**Shared copies.** A new save of the same world takes the bake from `saves/bakes` (`SharedBake_Before` /
`SharedBake_After`, #2371). A joined client's cache lives in `saves/mp_cache`, keyed by the world, not the player's
name (`JoinedErosionCachePath`, #2261). Scenarios use `saves/bench.sav.erosion`.

Stale notes: architecture.md and a comment in `erosion.h` still say `ERO6` (`terrain.gotcha-stale-terrain-notes`).

What not to do: never change the bake's result without a version bump (old caches would load as if valid); never
write the cache in place (`terrain.gotcha-stale-bake-cache`).
