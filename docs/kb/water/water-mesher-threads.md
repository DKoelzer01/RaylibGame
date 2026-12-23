---
id: water.water-mesher-threads
title: The water mesher runs on workers and reads only immutable snapshots
kind: invariant
area: water
topics: [rendering, mesher, jobs, threads]
sources: [src/engine/world.cpp:RequestWater, src/engine/world.cpp:UpdateWater, src/engine/voxel.cpp:BuildChunkWater, src/engine/voxel.cpp:MeshChunkWater, src/engine/waterfield.cpp:Current, src/engine/waterfield.h:WaterField::ChunkSampler, src/engine/object.cpp:Chunk::uploadWater]
paths: [src/engine/world.cpp, src/engine/voxel.cpp, src/engine/waterfield.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: reviewed
---
`MeshChunkWater` runs inside job-system jobs (`JobTag::WaterRebuild`, or a full node build). A water-only job
(`RequestWater`) captures the `DensityField` and the chunk's `ChunkWaterCache` as shared pointers to const data; each
build takes its own snapshot from `WaterField::Current()` on the worker. `Current()` and `Publish()` hold the water
field's mutex only to copy or update the published data (`Publish` also queues the dirty boxes).

Each build makes its own `ChunkSampler`; its memo and dense caches are not thread-safe, so a sampler is never shared
between jobs. A job never touches a `Chunk`: a water-only job pushes its `ChunkMeshData` to `waterResults` (a full
build to `results`) under `resultsMutex`. For water-only results the main thread (`UpdateWater`) drops one whose
terrain cache is no longer the chunk's (and marks the chunk dirty again) or whose snapshot `seq` is older.

Shared state `MeshChunkWater` writes includes atomic counters, the test probe (`WaterTriangleProbe_Set`, own mutex) and,
for inland water, the global water-surface tile cache: `levelAt` calls `WaterSurface::Reader::drawLevel`, whose
`tileFor` inserts into and evicts from the cache and reorders its LRU under watersurface.cpp's mutex.

Do not: mutate a published `Snapshot` or `Brick`; read the live simulation, a `Chunk` or GL from the mesher; hold a
lock across a build.
