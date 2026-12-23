---
id: water.gotcha-colapply-clamp-drop
title: colApply absorbs a neighbour's over/under amount and its final clamp can silently drop it
kind: gotcha
area: water
topics: [fluids, kernel, column-flow, mass-conservation]
sources: [src/engine/fluidkernel.cpp:Pass::colApply, src/engine/fluidkernel.cpp:Pass::headRoom, "#4166"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: draft
---
`FluidKernel::Pass::colApply` (fluidkernel.cpp): `nf = clamp(F(c) + delta, 0, cap)`, `cap = max(CAP(c), F(c))`. It then adds the overflow of the cell below (its own delta only) and the shortfall of the cell above, and clamps again.

**Trap:** that last clamp drops what does not fit, with no counter: above `cap` mass vanishes, below 0 mass appears.

**Headroom claimed twice (#4166):** `headRoom` counts the open cell over a taker, which may itself be a taker. Pass 3 subtracts that cell's inflow (`g.dem`) from the lower taker's room; pass 1 cannot, as `dem` is still accumulating.

**Do:** when a rig's mass changes, check these two absorptions first. Guard: `FluidCpuBench.RiverStructuresRigConservesUnitsExactly`.
