---
id: water.gotcha-fanout-substep-count
title: "A CPU tick's substep count is unbounded: the fused runner takes at most 4 per fan-out"
kind: gotcha
area: water
topics: [fluids, jobs]
sources: ["src/engine/fluid.cpp:RunJob", "src/engine/fluid.cpp:CpuTick", "src/engine/fluidkernel.cpp:TickFused", "src/engine/fluidkernel.cpp:PhaseBarrier", "#747"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893
status: draft
---
`RunJob` calls `CpuTick` with `3 * speed * gTickMul` substeps (speed from `Fluid::SetSpeed`, gTickMul the ticks caught up,
`TicksDue`), and `CpuTick` multiplies that by `SubstepScale()` (1 with column flow, unless `RAYLIBGAME_FLUID_SUBSTEP_SCALE=N` forces N). Speed has no upper limit.

`PhaseBarrier` has fixed phase-indexed counters (`kMaxPhases` = 24: one begin phase + 4 substeps x 5 phases). So
`FluidKernel::TickFused` runs one fan-out per group of at most 4 substeps: a fresh `PhaseBarrier` per group, a begin
phase only in the first group (none with `FLUID_CPU_FULLFIRST=1`), five phase slots per substep (gon plus four passes;
the column move is left out without columns).

Both CPU tick paths call `TickFused` when `RAYLIBGAME_FLUID_ONEFANOUT` is set (default off); otherwise they call
`BeginTick` (not with `FLUID_CPU_FULLFIRST=1`) and then `Substep` n times. A change to the substep has to reach both runners.
