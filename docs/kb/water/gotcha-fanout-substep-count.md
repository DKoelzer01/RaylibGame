---
id: water.gotcha-fanout-substep-count
title: "A CPU tick's substep count is unbounded: the fused runner chunks it 4 at a time"
kind: gotcha
area: water
topics: [fluids, jobs]
sources: ["docs/notes/water-one-fanout-per-tick.md", "src/engine/fluid.cpp:CpuTick", "src/engine/fluidkernel.cpp:PhaseBarrier", "#747"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: session-claim
supersedes: []
verified: "2026-12-13 fanout-step2-fused-runner-747"
status: draft
---
The substep count n a CPU tick runs is `3 * speed * gTickMul` at the CpuTick call site in fluid.cpp (kSubsteps, speed via
Fluid::SetSpeed, gTickMul from TicksDue - all in fluid.cpp), and it is unbounded as speed rises. Section 2 of the design note
water-one-fanout-per-tick.md and PhaseBarrier's kMaxPhases comment in fluidkernel.cpp assume at most 3 substeps per tick, so a
fused tick would overflow the phase-indexed counters. The fused runner - FluidKernel::TickFused in fluidkernel.cpp, #747 step 2 -
therefore runs one fan-out per group of at most 4 substeps: a fresh PhaseBarrier per group, a begin phase only for the first group,
five phases per substep (gon plus the four passes), so the phase index stays under kMaxPhases. Raising kMaxPhases or changing
PhaseBarrier was ruled out. TickFused is called from both CPU tick paths (CpuTick and CpuTickPersistent) behind RAYLIBGAME_FLUID_ONEFANOUT, default off (#747 step 3).
