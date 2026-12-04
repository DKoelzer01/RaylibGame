---
id: water.cpu-gpu-parity
title: The CPU and GPU fluid kernels must compute the same cells
kind: invariant
area: water
topics: [fluids, parity, gpu, determinism, multiplayer]
sources: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp:FluidKernel::Substep, resources/compute/fluid_step.comp, src/engine/fluid.cpp:FlushEnsures, src/engine/fluid.cpp:SiteGRoot, src/space/scenario.cpp:RunParity, "docs/notes/architecture.md Fluids", "#654", "#968", "#982", "#814"]
paths: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp, resources/compute/fluid_step.comp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
`src/engine/fluidkernel.cpp` (CPU) and `resources/compute/fluid_step.comp` (GPU) run the same passes over the same
packed layout: "a change to one is a change to the other" (fluidkernel.h). A server runs the CPU kernel, a
client the GPU one; lockstep results must match. Both headers say "three passes"; with column flow (default) there
are four.

How it is kept: integer atomics in the column limiter; GLSL divisions through `divRN`, products in `precise`
variables; face flows stored as IEEE halfs through `packHalfRN` (`half_rn.glsl`, #2116) and `FluidKernel::HalfRound`;
shared floats computed once on the host (`SiteGRoot`); new bricks made in one fixed order (`FlushEnsures`). Detail:
`water.gpu-step-invariants`.

Check: `game.exe --scenario-parity NAME [TICKS]` (GPU run, then `FLUID_CPU=1`, traces compared) and the `-cpu`
scenario twins. The target is bit-exact cells for every lockstep scenario. Known gap: the paths still part by a unit
(#968 (CPU and GPU diverge on a released reach)), informational in `tools/ci/known_failures.txt`. That is a tolerated
bug, not an accepted tolerance: it must be closed before multiplayer fluid (#333) relies on it, and a change must not
widen it (compare the parity output before and after).

A kernel spec names both files and the parity check. Steps: `water.recipe-kernel-change`.
