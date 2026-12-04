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
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
`sites` and every `Brick` in fluid.cpp belong to the step job while it runs; `simMx` guards them. The main thread
touches them only under `simMx` (`GpuTick` in `Fluid::Update`, the test readouts such as `HeadAt`) or after
`Fluid::WaitIdle()` (`Save`, `Load`, `Reset`).

Everything else goes one of two ways:
- **in:** a `Command` pushed under `cmdMx` (`OnTerrainEdit`, `Take`, `Pour`, `AddSource`), applied at the start of the
  next step. A pour or take shows one tick later at the earliest.
- **out:** the immutable `WaterField::Snapshot` (`WaterField::Current()`). Queries and chunk workers read it without
  locks.

`Classify` and the per-brick publish run in parallel; each writes only its own brick.

If broken: data races on bricks, or a hang. `running` must be cleared even when a queued job is dropped (`StepGuard`,
#1672: quit-to-menu froze in `WaitIdle`).

Do not add a per-frame `Fluid::` query that walks `sites`; read the snapshot.
