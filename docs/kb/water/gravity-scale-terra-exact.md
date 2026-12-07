---
id: water.gravity-scale-terra-exact
title: Fluid gravity scales by body, and is exactly 1 on Terra and in the sandbox
kind: invariant
area: water
topics: [fluids, gravity, determinism]
sources: [src/engine/fluid.cpp:FluidGravityScale, src/engine/fluid.cpp:SiteGRoot, src/engine/fluid.h:Fluid::GravityScale, src/engine/fluidkernel.h:FluidKernel::Grid, "#1942", "#2040", "docs/notes/decisions.md Fluids (#1942)"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp, resources/compute/fluid_step.comp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
The kernels' gravity is 9.81 m/s^2, tuned on Terra, times `FluidGravityScale(body)` = the body's `surfaceGravity` over
the home planet's (the planet that orbits nothing, else the first planet). It returns exactly `1.0f` on the home planet
and on a world with no planet (the sandbox), so their water is bit-identical to before #1942. The value is at least
0.01 (the GPU reads 0 as "not processed").

The kernels get `k = sqrt(scale)` per slot (`Grid::gRoot`, GPU: `inS`): `G k k` drives momentum, `k` scales the
levelling share. The host takes the root so both kernels multiply the same float.

`RAYLIBGAME_FLUID_GSCALE=<s>` forces the scale on every body (tests: `fluid/mass-ledger-luna` uses 0.16650).

If broken: every Terra and sandbox golden moves, or CPU and GPU part.
Open: #2040 (water poured on Luna spreads further and faster than on Terra) is not explained.
