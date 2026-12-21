---
id: water.gotcha-fused-pass-rows-zero
title: "TickFused fills gPassBusyMs only, not gPassMs: bench pass rows read 0 on the fused path"
kind: gotcha
area: water
topics: [fluids, cpu-tick, benches, perf]
sources: ["src/engine/fluidkernel.cpp:TickFused", "src/engine/fluidkernel.cpp:RunPass", "src/engine/fluid.cpp:RunCpuBench", "#1699", "#747"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1699
status: draft
---
FluidKernel::TickFused (src/engine/fluidkernel.cpp, fused runner for #747 behind RAYLIBGAME_FLUID_ONEFANOUT) sums per-slot busy time into gPassBusyMs only and never writes gPassMs; the old path's FluidKernel::RunPass fills gPassMs, which FluidKernel::PassTimingMs exposes and Fluid::RunCpuBench prints as the per-pass rows pass0-fall, pass1-plan, pass2-apply, pass3-move (kPassNames, src/engine/fluid.cpp). So on the fused path those per-pass rows read 0 and are not a regression signal; for fused-vs-old A/B use wall ms instead (CpuBenchResult::ms, gTickSecMs host sections). TickFused has no production caller yet: only the unit tests call it, so the rows stay non-zero until the fused runner is wired. TickFused's groupsOn (RAYLIBGAME_FLUID_GROUPS) and quarterLocal (FLUID_COL_QUARTER) env flags are static const, read once per process.
