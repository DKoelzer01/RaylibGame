---
id: water.switch-fluid-cpu
title: FLUID_CPU: run the fluid step on the CPU kernel
kind: switch
area: water
topics: [fluids, env, parity]
sources: [src/engine/fluid.cpp:Fluid::Update, src/engine/fluid.cpp:GpuInit, src/engine/fluid.h:Fluid::GpuMode, tools/ci/nightly_scenarios.txt, "#654", "#751"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
`FLUID_CPU` (no `RAYLIBGAME_` prefix), read with `EnvFlag` once, at the first tick: `gpuMode = !EnvFlag("FLUID_CPU") &&
GpuInit()`. Default: GPU compute when available, else the CPU kernel (the log line "Fluid: GPU compute" or "Fluid: CPU
(no compute)"). `Fluid::GpuMode()` reports it.

`FLUID_CPU=1` forces `FluidKernel::Substep` (fluidkernel.cpp), what a headless dedicated server runs. `FLUID_CPU=0` is
GPU (since #751).

Scenario twins end in `-cpu` (`fluid/u-bend-cpu`, `fluid/mass-ledger-cpu`, `fluid/take-kind-cpu`,
`fluid/lava-spread-cpu`, `fluid/u-bend-off-cpu`). The hosted null-GL shards have no compute shaders, so they should
run the CPU path (inferred, not seen in a log).

Cost: the CPU kernel at 0.25 m cells ran at about 25% of real time before the dry-cell skip (#747, the comment in `Fluid::Update`); not re-measured. `Fluid::FlowAt` returns 0 in CPU mode.
Nobody needs to confirm it: a test switch.
