---
id: water.gotcha-fused-pass-rows-zero
title: "TickFused fills gPassBusyMs only, not gPassMs: bench pass rows read 0 on the fused path"
kind: gotcha
area: water
topics: [fluids, cpu-tick, benches, perf]
sources: ["src/engine/fluidkernel.cpp:TickFused", "src/engine/fluidkernel.cpp:RunPass", "src/engine/fluid.cpp:RunCpuBench", "#1699", "#747", "src/engine/fluid.cpp:CpuTickPersistent", "src/engine/fluidkernel.cpp:PassBusyMs"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
FluidKernel::TickFused (src/engine/fluidkernel.cpp, fused runner for #747 behind RAYLIBGAME_FLUID_ONEFANOUT) sums per-slot busy time into gPassBusyMs only and never writes gPassMs; the old path's FluidKernel::RunPass fills gPassMs, which FluidKernel::PassTimingMs exposes and Fluid::RunCpuBench prints as the per-pass rows pass0-fall, pass1-plan, pass2-apply, pass3-move (kPassNames, src/engine/fluid.cpp). So on the fused path those per-pass rows read 0 and are not a regression signal; for fused-vs-old A/B use wall ms instead (CpuBenchResult::ms). Do not compare gTickSecMs sections either: `CpuTick` skips one `TickMark` when fused, so its labels from `begin` on shift. `CpuTick` and `CpuTickPersistent` call `TickFused` under `RAYLIBGAME_FLUID_ONEFANOUT` (default off). `RunCpuBench` also prints "busy" per-pass rows from `FluidKernel::PassBusyMs`, which stay filled on the fused path. TickFused's groupsOn (RAYLIBGAME_FLUID_GROUPS) env flag and the file-scope `quarter` (FLUID_COL_QUARTER) are static const, read once per process.
