---
id: terrain.invariant-bake-deterministic
title: The bake and the river network are the same on every machine
kind: invariant
area: terrain
topics: [erosion, rivers, determinism, multiplayer]
sources: [src/engine/erosion.h:PlanetErosion, src/engine/detmath.h, src/engine/voxel.cpp:RiverCacheKey, src/engine/world.cpp:WorldFingerprint, "#1905", "#1967", "#2525"]
paths: [src/engine/erosion.cpp, src/engine/rivers.cpp, src/engine/strata.cpp, src/engine/voxel.cpp, src/engine/detmath.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
The same seed and settings give the same bake grids (`PlanetErosion::hash()`) and the same river network
(`RiverNetwork::contentHash()`) on Windows and Linux, at any thread count.

Why: a joining client checks the host's bake hash and world fingerprint; a different world means players fall through
ground the host thinks is solid.

How it is kept:
- transcendental maths on the bake, strata and river paths uses `det::` functions (`src/engine/detmath.h`), never libm
  `sinf/cosf/powf/expf` (#1967);
- parallel passes must not depend on the order threads finish (`RAYLIBGAME_BAKE_THREADS` must not change the hash);
- no value read through a per-thread cache may feed the result. In the open river-profile work the bed rock was read
  through a thread-local column cache and the network changed with the core count (#2525, PR #2876 open; session-claim).

If broken: `tools/test_join.sh` reports differing hashes; unit tests `Voxel.BakeInputMatchesOneGoldenOnEveryPlatform`,
`Voxel.TerrainSamplesMatchOneGoldenOnEveryPlatform`, `DetMath.CloseToLibmAndTheSameBitsEverywhere` fail on one
platform.
