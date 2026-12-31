---
id: water.recipe-kernel-change
title: "How to change a fluid kernel rule: the CPU kernel, unit test, scenarios"
kind: recipe
area: water
topics: [fluids, cpu, tests, recipe]
sources: [src/engine/fluidkernel.cpp:FluidKernel::Substep, tools/ci/known_failures.txt, "#654", "#2291", "#4907"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluidkernel.h, src/engine/fluid.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w3
status: draft
---
Read first: `water.cpu-only-fluid-sim`, `water.kinds-never-mix`. The CPU kernel is the only one: the GPU twin is
deleted (#4907), so there is nothing to mirror or keep in step.

1. **Decide where the rule belongs.** If it can run on the host from published cells (as `CrustLava`, `LevelSite`,
   drying of sleeping bricks do), put it there. Only per-substep flow rules belong in the kernel.
2. **Change the rule in `Pass`** (`src/engine/fluidkernel.cpp`: `Pass::cell`, `colPair`, `colApply`, `fall`; both
   `Substep` and `TickFused`, the `RAYLIBGAME_FLUID_ONEFANOUT` path, run it; a change to pass order or per-substep setup
   goes in both) and add or extend a `FluidKernel.*` unit test in the
   same file (the block under `RAYLIBGAME_UNIT_TESTS`). It must fail before the change. Keep
   `DamBreakConservesWaterExactly`, `IsDeterministic` and `CellsNeverOverfill` green: integer units in, the same
   units out. A rule that fills an empty cell sets its kind from the giver.
3. **Both flow modes.** Column flow is the default, face flow (`FLUID_COLUMNS=0`) is still the escape: a rule in one
   path is checked for the other, or the spec says why it does not apply.
4. **Determinism.** Lockstep needs the same cells on every machine: no thread-order dependence (integer atomics or
   ordered merges), no wall-clock input, and keep float expressions' association (`water.fluid-step`). Check with the
   hash trace A/B (`water.recipe-fluid-trace-ab`) and the `-cpu` scenario twins.
5. **Where it runs.** "CI ok" covers unit tests and only the sandbox scenarios of the hosted null-GL shards; planet
   scenarios (`fluid/flow`) and the excluded `fluid/u-bend` are not in them. Those need a self-hosted runner dispatch
   (`water.test-map-where-tests-run`).
6. **Report** the unit test, the scenario results, and `known_failures.txt` lines that showed (do not re-diagnose them).

Do not: change a kernel constant to make one scenario pass (Terra and sandbox goldens move:
`water.gravity-scale-terra-exact`); hand a kernel change to code_worker as a design decision.
