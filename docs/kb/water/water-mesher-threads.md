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
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
`MeshChunkWater` runs inside job-system jobs (`JobTag::WaterRebuild`, or a full node build). Its inputs are captured as
shared pointers to const data: the `DensityField`, the chunk's `ChunkWaterCache`, and the snapshot from
`WaterField::Current()`. `Current()` and `Publish()` hold the water field's mutex only to copy or swap that pointer.

Each build makes its own `ChunkSampler`; its memo and dense caches are mutable and not thread-safe, so a sampler is
never shared between jobs. A job never touches a `Chunk`: it pushes its `ChunkMeshData` to `waterResults` under
`resultsMutex`, and the main thread (`UpdateWater`) uploads it, dropping a result built from an older terrain cache or
an older snapshot `seq`.

The mesher writes shared state only as atomic counters, plus the test probe (`WaterTriangleProbe_Set`, own mutex).

Do not: mutate a published `Snapshot` or `Brick`; read the live simulation, a `Chunk` or GL from the mesher; hold a
lock across a build.
