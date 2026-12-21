---
id: terrain.contract-ground-mesh-integrate
title: Ground mesh results are applied only in IntegrateResult; water-only uploads bypass it
kind: contract
area: terrain
topics: [meshing, chunks, terrain-edits, instrumentation]
sources: [src/engine/world.cpp:IntegrateResult, src/engine/world.cpp:RequestNode, src/engine/object.cpp:Chunk::setMesh, "#3679"]
paths: [src/engine/world.cpp, src/engine/object.cpp, src/engine/worldtypes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
`Chunk::setMesh` has exactly one call site: `IntegrateResult` in `src/engine/world.cpp`. The results queue is fed only by `RequestNode`'s two closures (the GPU job result and the CPU `BuildChunkMesh` result), so every ground mesh a chunk draws was built from the `TerrainDeltas` snapshot `RequestNode` captured.

The water-only path (`BuildChunkWater` into local data, then `uploadWater`) never enters that queue and never calls `setMesh`.

Consequence for instrumentation such as #3679's `builtEditRev`: stamping the edit revision at the `setMesh` call covers all ground builds; a water-only guard there is defensive only.

**Not:** do not hook ground-mesh bookkeeping into the water upload path, and do not add a second `setMesh` caller without updating this contract.
