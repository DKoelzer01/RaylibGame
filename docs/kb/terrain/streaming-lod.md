---
id: terrain.streaming-lod
title: LOD selection and chunk streaming
kind: subsystem
area: terrain
topics: [streaming, lod, jobs, performance]
sources: [src/engine/world.cpp:UpdateLod, src/engine/world.cpp:CollectDesired, src/engine/world.cpp:RequestNode, src/engine/world.h:LodSettings, src/engine/terraingpu.cpp, "#258", "#294", "#295", "#296", "#1603", "#2723", "#2802", "decisions.md Terrain detail", src/engine/world.cpp:UpdateWater, "#4867"]
paths: [src/engine/world.cpp, src/engine/world.h, src/engine/terraingpu.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**Selection** (`src/engine/world.cpp:UpdateLod`, main thread). `CollectDesired` walks each body's octree from its
roots: a node splits while the camera is closer than `lodSettings.lodFactor * node size` (hysteresis: a split node
merges back only 1.2x farther, `kMergeSlack`, #1603). Nodes wholly above `maxRadius() + 24 m`, inside `minRadius()`
or behind the horizon are skipped. Altitude counts toward the distance (`RAYLIBGAME_LOD_ALT=0` off). Per body, `UpdateLod`
returns early while the camera has moved under 1 m and the body is not marked dirty (`lodDirty`: a build arrived
or something changed); when zoomed and still it re-selects at most 10 times a second (#1579).

`LodSettings` (`lodFactor` is the factor in effect: `detailFactor`, or `fastFactor` when fast): `detailFactor` 2.5 (menus: Low 2, Medium 2.5, High 3, Ultra 4; `--lod F`), `fastFactor` 2.0 above
15 m/s until back under 10 m/s (`--lod-fast F`), `preloadRadius` 300 m (`--preload R`), `cacheVertices` 8 << 20 and
`cacheNodes` 40,000 (`--cache-verts M`, in millions). LOD selection stays distance-based (`terrain.decisions-streaming-gpu`).

**Requests.** At most 96 new requests a frame, nearest and coarsest first (#258). `RequestNode(p, key, priority)`
bumps the node's requested version and queues a `JobTag::ChunkPrep` job. With the GPU path, the worker builds the
height grid, island list and cave segment list and submits a `GpuBlockJob`; its `done` queues a `JobTag::ChunkMesh`
job. Otherwise the worker runs `BuildChunkMesh`. A result whose version is no longer wanted is skipped.

**Holes never open.** Old nodes stay drawn until every desired node overlapping them is ready. Near the camera a kept
coarse node is replaced a level at a time through bridge nodes (#2723; `RAYLIBGAME_LOD_BRIDGE=0` off). For 1 s (GUESS) after a camera
jump over 50 m there is no cross-fade (#2802; `RAYLIBGAME_LOD_JUMP_FADE=1` brings it back).

**Preload ring** (#294, #296): nodes the LOD would pick from any point within `preloadRadius` are built at background
priority (`kBackgroundPriority` 1e7) and kept resident; it pauses above 15 m/s (`kRingMaxSpeed`). **Cache** (#295):
unwanted nodes stay until the budgets are exceeded, least recently wanted first.

**Budgets** (`worldUpdate`): GPU density batches are limited by frame time (`TerrainGpu_SetLaunchLimit`,
`TerrainGpu_SetFrameBudget`, 2.0 ms GUESS); uploads nearest first, at most 64 a frame (1,024 during the spawn
preload). Switches: `terrain.switch-streaming`. Tests: `terrain.test-map-streaming`.

Do not add a blocking wait for chunks on the main thread, and do not remove the "keep until covered" rule to save
memory: it is what prevents holes.

**Water-cache sweep** (#4867, `UpdateWater`): dropping `waterCache` from chunks not drawn for 5 s walks only the chunks
that hold one (`Chunk::setWaterCache` keeps the list), spread over `kSweepSlices` frames. Set the cache only through
`setWaterCache`: a chunk missing from the list is never evicted.
