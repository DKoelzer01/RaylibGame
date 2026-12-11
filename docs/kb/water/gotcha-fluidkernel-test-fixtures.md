---
id: water.gotcha-fluidkernel-test-fixtures
title: FluidKernel unit tests: column mode is the Params default, and DamBreak edges are walls
kind: gotcha
area: water
topics: [fluids, tests, column-flow]
sources: [src/engine/fluidkernel.h:FluidKernel::Params, src/engine/fluidkernel.cpp:Pass::neighbour, src/engine/fluidkernel.cpp:DamBreak, "#2762"]
paths: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
**Mode:** `Params.columns = EnvFlagOr("FLUID_COLUMNS", true)` is on by default and the test helper `WaterParams()` leaves it. A test that must run the column path deterministically sets `p.columns = true` right after `WaterParams()` (see water.switch-fluid-columns). Column mode runs CPU-side in unit tests: pass 1 plans the pairs, pass 3 applies the deltas with integer atomics.

**Walls:** `Pass::neighbour` maps an out-of-range coordinate to a face slot and returns `g.nbr[slot*6+face]`; -1 means no neighbour. The `DamBreak(n, removeDam)` fixture links only the +-x faces between bricks, so every other domain edge is an implicit wall (`colPair` returns 0 for a missing neighbour). A test needing a wall at x = 0 adds no cells: the missing -1 link is the wall. The floor is the fixture's own (z=0 solid per slot).
