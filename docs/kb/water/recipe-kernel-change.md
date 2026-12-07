---
id: water.recipe-kernel-change
title: How to change a fluid kernel rule: CPU, GPU twin, unit test, parity, where it runs
kind: recipe
area: water
topics: [fluids, parity, gpu, tests, recipe]
sources: [src/engine/fluidkernel.cpp:FluidKernel::Substep, resources/compute/fluid_step.comp, resources/compute/half_rn.glsl, src/space/scenario.cpp:RunParity, tools/ci/known_failures.txt, .github/workflows/selfhosted.yml, "#654", "#968", "#2116", "#2291"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluidkernel.h, resources/compute/fluid_step.comp, src/engine/fluid.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Read first: `water.cpu-gpu-parity`, `water.gpu-step-invariants`, `water.kinds-never-mix`.

1. **Decide where the rule belongs.** If it can run on the host from published or mirrored cells (as `CrustLava`,
   `LevelSite`, drying of sleeping bricks do), put it there: one implementation, no parity surface. Host changes to
   cells go through `GpuDelta` (`water.gotcha-gpu-mirror-lag`). Only per-substep flow rules belong in the kernels.
2. **CPU first.** Change `FluidKernel::Substep` (`src/engine/fluidkernel.cpp`) and add or extend a `FluidKernel.*`
   unit test in the same file (the block under `RAYLIBGAME_UNIT_TESTS`). It must fail before the change. Keep
   `DamBreakConservesWaterExactly`, `IsDeterministic` and `CellsNeverOverfill` green: integer units in, the same
   units out.
3. **GPU twin in the same PR.** Mirror the rule in `resources/compute/fluid_step.comp`, same pass, same order of
   operations. Divisions through `divRN`, products in `precise` variables, halfs through `packHalfRN`; site floats
   come from the host as uniforms. A rule that fills an empty cell sets its kind from the giver, in both.
4. **Both flow modes.** Column flow is the default, face flow (`FLUID_COLUMNS=0`) is still the escape: a rule in one
   path is checked for the other, or the spec says why it does not apply.
5. **Parity.** `game.exe --scenario-parity fluid/flow 400` and `fluid/u-bend 400`, before and after: the change must
   not add divergence (#968 is the known, informational one). Add a `-cpu` twin (`s.env = { { "FLUID_CPU", "1" } }`)
   to the scenario that covers the rule.
6. **Where it runs.** The hosted null-GL shards have no compute shaders: they test the CPU kernel only. The GPU
   kernel is tested on the deweyserver runner (`gh workflow run selfhosted.yml -r <branch>`, label the PR
   `runner-evidence`) or on this PC with the machine slot. A green "CI ok" alone says nothing about the shader.
7. **Report** the unit test, the parity result for both scenarios, the runner run, and `known_failures.txt` lines
   that showed (do not re-diagnose them).

Do not: change a kernel constant to make one scenario pass (Terra and sandbox goldens move:
`water.gravity-scale-terra-exact`); hand a kernel change to code_worker as a single-file chunk (it is two files and a
design decision).
