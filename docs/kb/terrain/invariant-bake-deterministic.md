---
id: terrain.invariant-bake-deterministic
title: The bake and the river network are the same on every machine
kind: invariant
area: terrain
topics: [erosion, rivers, determinism, multiplayer]
sources: [src/engine/erosion.h:PlanetErosion, src/engine/detmath.h, src/engine/voxel.cpp:RiverCacheKey, src/engine/world.cpp:WorldFingerprint, "#1905", "#1967", "#2525", src/engine/erosion.cpp, "#2527"]
paths: [src/engine/erosion.cpp, src/engine/rivers.cpp, src/engine/strata.cpp, src/engine/voxel.cpp, src/engine/detmath.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
The same seed and settings give the same bake grids (`PlanetErosion::hash()`) and the same river network
(`RiverNetwork::contentHash()`) on Windows and Linux, at any thread count.

Why: a joining client checks the host's bake hash and world fingerprint; a different world means players fall through
ground the host thinks is solid.

How it is kept:
- transcendental maths on the bake, strata and river paths uses `det::` functions (`src/engine/detmath.h`), never libm
  `sinf/cosf/powf/expf` (#1967);
- parallel passes must not depend on the order threads finish (`RAYLIBGAME_BAKE_THREADS` must not change the hash);
- per-cell scratch in a pool lambda (e.g. the `int nb[8]` that `flowNeighbours` writes) is declared inside the lambda:
  one shared array is a data race that made a derived grid differ between identical bakes (#2527), and a field that is
  not hashed yet will not show in the bake hash;
- no value read through a per-thread cache may feed the result. `CachedColumn` (`src/engine/voxel.cpp`) keeps the
  strata column of the first point asked in each 16 m cell, per thread: in the river-profile work (#2525) the bed
  rock read through it made the network differ with the core count (`terrain.gotcha-thread-local-caches`).

If broken: `tools/test_join.sh` reports differing hashes; unit tests `Voxel.BakeInputMatchesOneGoldenOnEveryPlatform`,
`Voxel.TerrainSamplesMatchOneGoldenOnEveryPlatform`, `DetMath.CloseToLibmAndTheSameBitsEverywhere` fail on one
platform.
