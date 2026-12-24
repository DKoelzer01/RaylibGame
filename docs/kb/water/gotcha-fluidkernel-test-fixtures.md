---
id: water.gotcha-fluidkernel-test-fixtures
title: "FluidKernel unit tests: column mode is the Params default, and DamBreak edges are walls"
kind: gotcha
area: water
topics: [fluids, tests, column-flow]
sources: [src/engine/fluidkernel.h:FluidKernel::Params, src/engine/fluidkernel.cpp:Pass::neighbour, src/engine/fluidkernel.cpp:DamBreak, src/engine/fluidkernel.cpp:Substep, src/engine/fluidkernel.cpp:RunPass, "#2762"]
paths: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w3
status: draft
---
**Mode:** `Params.columns = EnvFlagOr("FLUID_COLUMNS", true)` is on by default and the test helper `WaterParams()` leaves it. A test that must run the column path deterministically sets `p.columns = true` right after `WaterParams()` (see water.switch-fluid-columns). Column mode runs CPU-side in unit tests: pass 1 plans the pairs, pass 3 moves the planned units into `Grid::delta` with integer atomics, pass 2 applies them to the cells. One `FluidKernel::Substep` fans out `RunPass` once per active pass - 4 calls with columns on (passes 0, 1, 3, 2), 3 with it off - so a test that counts pass invocations or worker jobs must set `p.columns` explicitly to know whether to expect 3 or 4 fan-outs.

**Walls:** `Pass::neighbour` maps an out-of-range coordinate to a face slot and returns `g.nbr[slot*6+face]`; -1 means no neighbour. It writes the face slot into `fu` on the absent return too (-1, `processed = false`); callers test `fu >= 0 && !pu` (e.g. `askAbove`): a packed-but-unprocessed neighbour and an absent one raise the same flag; a kernel change returning before writing `fu` would break that. The `DamBreak(n, removeDam)` fixture links only the +-x faces between bricks, so every other domain edge is an implicit wall (`colPair` returns 0 for a missing neighbour). A test needing a wall at x = 0 adds no cells: the missing -1 link is the wall. The floor is the fixture's own (z=0 solid per slot).

**Identity tests (#747 pattern):** `Fluid::StateHash` is host-level, so kernel bit-identity tests compare the `Grid` arrays element-wise (`a`, `b`, `pr`, `carry`, `flags`, `gmask`) and `faceP` per component. Rig: `DamBreak(3, true)` + `RunSubsteps`; set `p.columns` explicitly. A/B both paths with per-call env reads (no static cache - water.gotcha-env-flag-styles); on Windows set `"0"`/`"1"` with `_putenv_s`, never an empty value (`EnvFlagOr` reads empty as the default; a numeric `getenv`+`atoi` reads it as 0). Unsetting uses `_putenv("NAME=")` (`unsetenv` off Windows) as the ring-trim helper does (fluid.cpp, the `FluidRingTrim` rig).
