---
id: water.switch-fluid-cpu
title: "FLUID_CPU: removed switch, water always runs on the CPU"
kind: switch
area: water
topics: [fluids, env, parity]
sources: [src/engine/fluidkernel.cpp:Substep, src/engine/envflag.h, tools/ci/nightly_scenarios.txt, "docs/notes/decisions.md:1458", "#654", "#4907"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot fact-check
status: reviewed
---

**Obsolete (user ruling 2026-12-12 "Water: CPU only"; GPU sim deleted, #4907):** the `FLUID_CPU` switch no longer
exists: nothing in src/ or tools/ reads it (the only `FLUID_CPU_*` read left is `FLUID_CPU_FULLFIRST`), and water
always runs the CPU kernel `FluidKernel::Substep` (`water.cpu-only-fluid-sim`; see the comment in
src/engine/envflag.h). The `-cpu` scenario twins still exist but no longer set the flag (for example
`fluid/u-bend-cpu` is a plain `Build(s)`); they are named variants now.
Do not re-add a GPU/CPU selector without a new user ruling.
