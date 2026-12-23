---
id: core.threads
title: Which threads exist and what runs on each (main, job pool, factory, audio, world generation)
kind: subsystem
area: core
topics: [threads, jobs, fluids, audio, factory]
sources: [src/space/main.cpp:main, src/engine/jobsystem.cpp, src/engine/fluid.cpp, src/engine/fluidkernel.cpp, src/engine/factory.cpp:Lockstep, src/engine/factory.h, src/engine/steamaudio.cpp, src/engine/steamaudio.h, src/engine/audiospatial.h, src/engine/audio.cpp, src/engine/utils/logger.cpp, src/engine/world.cpp, src/engine/erosion.cpp, src/engine/rivers.cpp, src/space/recorder.cpp, "#1671", "#387", "src/engine/factory.cpp:Tables", "#4878"]
paths: [src/engine/jobsystem.cpp, src/engine/fluid.cpp, src/engine/factory.cpp, src/engine/steamaudio.cpp, src/engine/utils/logger.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Log lines carry the thread's name (`Log_SetThreadName`; an unnamed thread shows as `t1`, `t2`...).

| thread | log name | what runs there |
|---|---|---|
| main | `main` | all raylib and GL calls, the frame loop, the fixed 60 Hz gameplay steps (`core.sim-clock`), `Fluid::Update` and every `Fluid::` query, GPU uploads (`core.gl-main-thread`) |
| job pool | `job0`, `job1`... | `WorldJobs()`: `CpuThreads() - 1` workers (hardware threads, capped by `RAYLIBGAME_CPU_THREADS`), below normal priority (`core.job-system`): chunk prep and meshing, foliage, water meshes, the CPU fluid step |
| factory | `factory`, `factory-w` | the factory's own sim thread (20 Hz ticks x speed, granted by `Advance(simDt)` from the main thread) and its workers: `hardware_concurrency() / 4` clamped to 1..4, or `RAYLIBGAME_FACTORY_WORKERS` (1..4) |
| audio mixing | unnamed | miniaudio's one mixing thread: raylib calls every stream callback from it (audiospatial.h); the per-voice effects run here |
| audio simulation | unnamed | Steam Audio's `SimLoop` (steamaudio.cpp): occlusion and reverb rays about every 100 ms, results read by the mixing thread |
| log | `log` | flushes log.txt every 500 ms |

**The fluid step** (detail: `water.fluid-step`): in CPU mode the main thread submits one job to the pool (`JobTag::Fluid`,
priority -0.5); inside it the kernel fans out with `ParallelParts` at priority -3.0, the calling thread taking a share
(#1671). In GPU mode the step runs on the main thread as compute dispatches. So "the fluid thread" does not exist: it
is a pool job or the main thread.

**Short-lived threads** made with plain `std::thread`, not the pool: world generation (the erosion bake thread in
world.cpp behind the loading screen; teams of up to 16 in erosion.cpp, rivers.cpp, canyons.cpp), the recorder's writer
and PNG threads, the new-world map preview, the server console, bug-report sends.

**Rules**
- Only the main thread touches raylib and GL.
- State shared with the factory or audio threads goes through their own locks and atomics: read that file's comments
  before adding a reader.
- Work on the factory, audio and socket threads advances with the wall clock, not with sim time
  (`core.gotcha-sim-vs-wall-time`); `RAYLIBGAME_FACTORY_LOCKSTEP` makes the factory wait (`core.switch-lockstep`).
- Prefer `WorldJobs()` for new background work (inferred from the pool's role; no written rule was found).

**Network (GNS):** game code never runs on GameNetworkingSockets' own threads. `Net_Poll()` (net.cpp) calls
`RunCallbacks()`, so the status callback (`OnStatus`: accepts, connects, disconnects) runs on the thread that called
`Net_Poll`, and messages are pulled with `ReceiveMessagesOnPollGroup`. The callers are the frame loop (main.cpp), the
client's update (netclient.cpp) and the host's (hostserver.cpp): net handlers may touch the world without a lock, and
must not be moved to a worker. Only the transport's delivery timing follows the wall clock.

Not checked: the exact locks of each subsystem.

**std::deque is not safe to read while another thread appends:** `operator[]` walks the block map that `push_back` can reallocate, even though the elements do not move. Use fixed-capacity storage, write the element, then publish the count with release and read it with acquire (`Tables` in src/engine/factory.cpp, #4878).
