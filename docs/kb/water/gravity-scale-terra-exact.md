---
id: water.gravity-scale-terra-exact
title: Fluid gravity scales by body, and is exactly 1 on the home planet
kind: invariant
area: water
topics: [fluids, gravity, determinism]
sources: [src/engine/fluid.cpp:FluidGravityScale, src/engine/fluid.cpp:SiteGRoot, src/engine/fluid.h:Fluid::GravityScale, src/engine/fluidkernel.h:FluidKernel::Grid, "#1942", "#2040", "docs/notes/decisions.md Fluids (#1942)"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893-g1
status: reviewed
---
The kernels' gravity is 9.81 m/s^2, tuned on Terra, times `FluidGravityScale(body)` = the body's `surfaceGravity` over
the home planet's (the planet that orbits nothing, else the first planet). It returns exactly `1.0f` on the home planet
(in the sandbox too, where the planet is a flat test plane) and on a world with no planet, so their water is
bit-identical to before #1942. A computed scale is at least 0.01.

The kernel gets `k = sqrt(scale)` per slot (`Grid::gRoot`): `G k k` drives momentum. `k` alone scales the
levelling share in the face rules (`faceFlow`), which run only with column flow off; column flow is the default.

`RAYLIBGAME_FLUID_GSCALE=<s>` forces the scale on every body (tests: `fluid/mass-ledger-luna` uses 0.16650).

If broken: every Terra and sandbox golden moves.
Open: #2040 (water poured on Luna spreads further and faster than on Terra) is not explained.
