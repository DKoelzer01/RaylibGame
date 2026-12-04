---
id: water.switch-fluid-columns
title: FLUID_COLUMNS: column-pair flow (default on) or the old face flow
kind: switch
area: water
topics: [fluids, env, column-flow]
sources: [src/engine/fluidkernel.h:FluidKernel::Params, src/engine/fluid.cpp:SubstepScale, src/engine/fluid.cpp:GpuInit, "#2291", "#680", "docs/notes/decisions.md Water: column-pair"]
paths: [src/engine/fluidkernel.h, src/engine/fluid.cpp, resources/compute/fluid_step.comp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
`FLUID_COLUMNS` (no prefix), `EnvFlagOr("FLUID_COLUMNS", true)`: **on by default** since #2291 (user, 2026-11-28: "make
column flow default on"; the face flow moved deep water through one cell layer and a river heaped behind a dam).
`FLUID_COLUMNS=0` = the per-face flow, kept as the escape for one playtest cycle.

It is read in three places that must agree: `FluidKernel::Params::columns`, `SubstepScale()` and `GpuInit` (`G.colOn`,
which allocates the column scratch buffer). With face flow `SubstepScale()` is 4 at 0.25 m cells; with columns it is 1.

Related: `FLUID_NOADVECT=1` stops column flows carrying their momentum downstream (A/B).

Open points with columns (issue text): more bricks stay awake at a dam (~1650 against ~900) and thin sheets may stall
(review hypothesis S1, unverified). Removing the face path is the user's call, not a spec's.
