---
id: core.gotcha-unload-spin
title: unloadWorld clears queued jobs, then waits at most 300 ms of wall clock for running workers
kind: gotcha
area: core
topics: [jobs, world-teardown, threads]
sources: [src/engine/world.cpp:unloadWorld, "#1133"]
paths: [src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893t
status: draft
---
`unloadWorld` (src/engine/world.cpp) runs the unload hooks first, then calls `Jobs().clearQueued()`: queued jobs are dropped; in-flight jobs finish but their results are dropped (planetoid ids are gone). It then yields in a wall-clock spin while workers run: `while (Jobs().running() > 0 && std::chrono::steady_clock::now() < waitUntil) std::this_thread::yield();`, with waitUntil a `steady_clock` deadline 300 ms after the spin starts. When the deadline passes, teardown continues regardless of workers still running: `Factory::Reset()`, `Fluid::Reset()`, `world.objects.clear()`, `TerrainArena_Unload()` and `TerrainGpu_Unload()` all run, and late job results are dropped. The bound is wall clock, not a job count: a teardown whose builds take longer than 300 ms proceeds with workers still running.
Why late jobs are safe: core.invariant-jobs-own-their-data.
