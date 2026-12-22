---
id: core.invariant-jobs-own-their-data
title: A pool job must own the data it reads, because unloadWorld can tear the world down under it
kind: invariant
area: core
topics: [jobs, world-teardown, threads]
sources: [src/engine/world.cpp:unloadWorld, src/engine/fluid.cpp:Fluid::Reset, src/engine/trees.cpp:TreeSystem, "#2833"]
paths: [src/engine/world.cpp, src/engine/fluid.cpp, src/engine/trees.cpp, src/engine/jobsystem.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-batch-9
status: draft
---
A job submitted to the pool may still run after `unloadWorld`'s 300 ms bound (core.gotcha-unload-spin), so it must hold
`shared_ptr` or value copies of what it reads: chunk, ring, water, tree, micro-section, far-sphere, map and `TerrainFold`
jobs do. A raw pointer is safe only beside its owner (`RingParams::planet` points into `RingParams::field`).
A fan-out that borrows the caller's data must make the caller wait (`AiParallelFor`).
Fluid steps are drained instead: `Fluid::Reset` calls `WaitIdle` (no time limit) before `world.objects.clear()`, and
`StepGuard` clears `running` when `clearQueued` drops a queued step, so the wait cannot hang.
Such a late job then only gives stale results. This comes from reading capture lists, not from a sanitizer run.
