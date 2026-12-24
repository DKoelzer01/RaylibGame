---
id: water.switch-fluid-columns
title: "FLUID_COLUMNS: column-pair flow (default on) or the old face flow"
kind: switch
area: water
topics: [fluids, env, column-flow]
sources: [src/engine/fluidkernel.h:FluidKernel::Params, src/engine/fluid.cpp:SubstepScale, "#2291", "#680", "docs/notes/decisions.md Water: column-pair"]
paths: [src/engine/fluidkernel.h, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893
status: reviewed
---
`FLUID_COLUMNS` (no prefix), `EnvFlagOr("FLUID_COLUMNS", true)`: **on by default** since #2291 (user, 2026-11-28: "make
column flow default on"; the face flow moved deep water through one cell layer and a river heaped behind a dam).
`FLUID_COLUMNS=0` = the per-face flow, kept as the escape for one playtest cycle.

It is read in two places that must agree: `FluidKernel::Params::columns` and `SubstepScale()`. With face flow
`SubstepScale()` is 4 at 0.25 m cells; with columns it is 1. `RAYLIBGAME_FLUID_SUBSTEP_SCALE=N` overrides both.

Related: `FLUID_NOADVECT=1` stops column flows carrying their momentum downstream (A/B).
