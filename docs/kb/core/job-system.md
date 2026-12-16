---
id: core.job-system
title: "The job system: one shared worker pool with priorities"
kind: subsystem
area: core
topics: [threads, jobs, workers]
sources: [src/engine/jobsystem.h:JobSystem, src/engine/jobsystem.h:ParallelParts, src/engine/jobsystem.h:JobTag, src/engine/jobsystem.cpp, src/engine/world.h:WorldJobs, src/engine/worldtypes.h:Planetoid, "#387", "#296", "#1671", "#747", "#4089"]
paths: [src/engine/jobsystem.h, src/engine/jobsystem.cpp, src/engine/world.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
`JobSystem` (src/engine/jobsystem.h) is a fixed-size worker pool with a priority queue. The shared pool is
`WorldJobs()` (world.h): chunk builds, foliage tiles, and what other subsystems submit.

**API**
- `JobSystem(unsigned threadCount = 0)`: 0 = `CpuThreads() - 1`, at least 1 (`CpuThreads()` is the hardware thread count, capped by `RAYLIBGAME_CPU_THREADS`; src/engine/utils/cputhreads.h); `RAYLIBGAME_JOB_THREADS=N` overrides it when the argument is 0. Workers are named `job0`, `job1`, ...
- `void submit(float priority, std::function<void()> fn, bool background = false, JobTag tag = JobTag::Other)`:
  a **lower** priority value runs first; equal priorities run in submission order.
- `JobTag`: `Other, ChunkPrep, ChunkMesh, RingCollect, WaterRebuild, Trees, Fluid, FarSphere, NavMap, TerrainFold`
  (per-tag counters `queuedOf`, `submittedOf`, `doneOf`). `tagNext(t)` tags the next submit from this thread.
- Foreground and background: a job is background when `background` is set or its priority is at or above
  `setBackgroundFrom(p)` (the preload ring, #296). `foregroundIdle()` is true when no foreground job is queued or
  running; `idle()` when nothing at all is.
- `clearQueued()` discards jobs that have not started. The destructor drops queued jobs and waits for running ones.
  `quiesce(maxMs)` (#2833, #1393) is the teardown drain: it closes the pool (later `submit`s are dropped), drops
  queued jobs and waits up to `maxMs` ms for in-flight ones, returning false on timeout and logging the tags still
  running (per-tag `runningBy` counters). Exit order: the exit paths never call `unloadWorld` - the scene is
  destroyed at the end of main's scope (src/space/main.cpp, "scenes destroyed here") while the pool (a
  `std::unique_ptr` in world.cpp's anonymous namespace) is destroyed only at static destruction, so main.cpp
  drains with a bounded `WorldJobs().quiesce(...)` right after the frame loop. `unloadWorld` (SaveAndQuit to
  menu only) keeps the pool open for the next world, with its own `clearQueued` plus a bounded wait for running
  jobs (#270: it must never block for seconds; the budget is the millisecond constant in unloadWorld, world.cpp).
- `ParallelParts(js, parts, fn, priority, tag)`: runs `fn(0..parts-1)` over the pool **and the calling thread**, returns
  when all are done. Safe from inside a pool job (#1671: a nested fork/join hung with one worker; the caller and helper jobs pull parts from one counter, so the caller runs whatever no worker picks up, e.g. with the only worker busy running the caller, or after `clearQueued` dropped the helpers). Parts must write
  disjoint data. The barrier is `SpinWaitBackoff` (jobsystem.h): yield up to `kBackoffYields` times, then pause-spin rounds (x86
  `pause`, one `yield` per round) until done - it never sleeps, because on Windows a `sleep_for` shorter than one timer
  tick costs the whole tick (~15.6 ms measured) and PR #4095's 50 us sleep steps cost more than the unbounded yield
  spin they replaced (#747). `Fluid::WaitIdle`
  (fluid.cpp) waits the same way.

**Rules**
- Jobs must not touch raylib or GL: workers produce CPU data, the main thread uploads it (`core.gl-main-thread`).
- Immutable snapshots are the pattern for sharing: `Planetoid::field` (`shared_ptr<const DensityField>`) and
  `Planetoid::edits` (`shared_ptr<const TerrainDeltas>`) are "immutable, shared with workers" (worldtypes.h); the main
  thread swaps in a new snapshot, a job keeps the one it captured.
- A queued job may be dropped (`clearQueued`, the destructor): never keep state that only a queued job would release.
- Workers run below normal thread priority by default (#387); `RAYLIBGAME_JOB_PRIORITY=normal` turns that off (only
  the value's first letter `n` is tested).
- Inside a job, fan out with `ParallelParts`, not with submit-and-wait.

**Who uses it, seen in code:** the CPU fluid step is one job (`JobTag::Fluid`, priority -0.5, started by the main
thread) that fans out with `ParallelParts` at -3.0 (fluid.cpp, fluidkernel.cpp). Other callers' priorities: read them.

**The preload ring** (#294/#296, #4089): ring builds go through RequestNode into this same pool at `kBackgroundPriority`
(world.cpp), so they run only while no foreground job is queued or running. While the ring is not urgent
(`BeginSpawnPreload`, world.h, not called) worldUpdate's spare-time gate submits ring nodes only while the backlog
(`Jobs().queued() + TerrainGpu_Pending()`) stays under twice the pool's thread count. `WorldIdle()` ignores ring
builds, so a loading screen that ends on idle can close with the ring unbuilt; `SpawnPreloadPending` (world.h) tracks
`gPreloadUrgent` - set by `BeginSpawnPreload`, cleared when the ring completes. At a low `RAYLIBGAME_CPU_THREADS` cap
the foreground drain takes proportionally longer and the ring starves near 0% through the loading screen: starvation,
not a deadlock (`ParallelParts` self-pulls, jobsystem.h; the RingCollect job is submitted at priority 0, world.cpp).
The loading screen's budget is wall clock, set in main.cpp's loading branch: `RAYLIBGAME_LOAD_TIMEOUT_S` (#2436)
overrides it, then the scenario default (#2586) and the preparing/play defaults.

**Fan-out cost of one CPU fluid tick (#747).** A CPU tick fans out about fifteen times (12 `RunPass` + `BeginTick` + pack/unpack, then the publish passes on top): the slot-table pack and
unpack (`ParallelSlots`, fluid.cpp), `FluidKernel::BeginTick`, four `RunPass` per substep over `kSubsteps` substeps
(fluidkernel.cpp), and the publish passes (fluid.cpp). Each fan-out ends in the caller's barrier wait. With the pool
at its cap (`CpuThreads() - 1` workers, jobsystem.cpp) and `ParallelParts` called from inside a pool job (the fluid
path `RunJob` -> `CpuTick`), the calling worker is one of the cap: parts = N wants N - 1 helpers plus the caller, so
only N - 2 workers are free and the last helper queues while the caller waits - the single-worker case of #1671
generalised. The dry-cell skip (#747) cut the work per fan-out, not the fan-out count.

**Other threads** are not this pool (`core.threads`): the factory's own thread and workers, audio, the log flusher,
world generation's own `std::thread` teams.
