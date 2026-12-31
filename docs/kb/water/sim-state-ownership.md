---
id: water.sim-state-ownership
title: The step job owns the simulation state; everyone else uses commands and snapshots
kind: invariant
area: water
topics: [fluids, threads, jobs]
sources: [src/engine/fluid.cpp:simMx, src/engine/fluid.cpp:cmdMx, src/engine/fluid.cpp:RunJob, src/engine/fluid.cpp:Fluid::Update, src/engine/fluid.cpp:Fluid::Take, src/engine/fluid.cpp:Fluid::WaitIdle, src/engine/waterfield.h:WaterField::Current, "#1672"]
paths: [src/engine/fluid.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893-g1
status: reviewed
---
`sites` and every `Brick` in fluid.cpp belong to the step job while it runs; `simMx` guards them. The main thread
touches them under `simMx` (the pre-job checks in `Fluid::Update`, the test readouts such as `HeadAt`); `Save`,
`Load` and `Reset` call `Fluid::WaitIdle()` first and then lock it. Exception: `Fluid::StepToTick` (lockstep
catch-up) runs `CpuTick` on the calling thread with neither; nothing outside fluid.cpp calls it or `NoteStamp`.

Other callers go mainly one of two ways:
- **in:** a `Command` pushed under `cmdMx` (`OnTerrainEdit`, `Take`, `Pour`, `AddSource`), applied at the start of the
  next step. A pour or take shows one tick later at the earliest.
- **out:** the immutable `WaterField::Snapshot` (`WaterField::Current()`). Queries and chunk workers read it without
  `simMx`.

`Classify` and the per-brick publish run in parallel; each writes only its own brick.

If broken: data races on bricks, or a hang. `running` must be cleared even when a queued job is dropped (`StepGuard`,
#1672: quit-to-menu froze in `WaitIdle`).

Do not add a per-frame `Fluid::` query that walks `sites`; read the snapshot.
