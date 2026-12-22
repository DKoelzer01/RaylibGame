---
id: water.contract-fluid-sim-switches
title: Every env read in the fluid sim files is classified, in Fluid_SimSwitches or the audit's kNonSim
kind: contract
area: water
topics: [fluids, env, testing]
sources: [src/engine/fluid.cpp:Fluid_SimSwitches, src/engine/fluidkernel.h:FluidKernel::Params, docs/notes/fluid-sim-switches.md]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp, src/engine/fluidkernel.h, docs/notes/fluid-sim-switches.md]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck-w2
status: draft
---
`Fluid_SimSwitches()` (fluid.cpp) lists the sim-affecting environment switches the three fluid sim files read (fluid.cpp, fluidkernel.cpp, fluidkernel.h); the FluidSimSwitchAudit
unit test (fluid.cpp unit-test block) fails when a read is missing, and docs/notes/fluid-sim-switches.md is the human
copy. A new sim-affecting `getenv`/`EnvFlag` read goes in both the list and the doc. Scope: the audit parses code only - every read must be in `Fluid_SimSwitches()` or the test's `kNonSim` array (draw-only, logging, diagnostics, or a perf-path A/B whose identity is claimed in a comment or covered by a test; `RAYLIBGAME_FLUID_RING_TRIM` is one). The docs row is convention; the test never reads it. The test also fails on a stale `Fluid_SimSwitches()` entry that none of the three reads. The audit's scan list lives in the test: its body loops over a hard-coded path list {src/engine/fluid.cpp, src/engine/fluidkernel.cpp, src/engine/fluidkernel.h}, so an env read in a file outside that list never fails the audit, however much it changes the sim. `FluidKernel::Params` (fluidkernel.h) reads sim-affecting switches (RAYLIBGAME_FLUID_PRESSURE, RAYLIBGAME_FLUID_SHARE_INT, FLUID_CARRY, FLUID_DAMP) and they are listed. To widen coverage, add the file to the test's path list AND list its switches in `Fluid_SimSwitches()`'s `kSimSwitches` AND add a docs row.

The audit matches READ CALLS, not name prefixes: several sim-affecting switches carry no `RAYLIBGAME_` prefix
(`FLUID_COLUMNS`, `FLUID_NOADVECT`, `FLUID_ADVECT_Q`, `FLUID_COL_QUARTER`, `FLUID_CARRY`, `FLUID_DAMP`) and are still listed. Do not infer
"unprefixed = not sim-affecting."

Most sim-affecting switches are not lockstep-gated (the "gated" column of the doc; lockstep pins
`RAYLIBGAME_STEADY_NET` and `RAYLIBGAME_STEADY_SNAPSHOT`). No handshake compares env between host and client yet:
nothing outside the test calls `Fluid_SimSwitches()` (#333). `RAYLIBGAME_FLUID_DIAG=1` floods stdout with per-brick `[fluid-diag]` lines - never serve
as a code_worker test_cmd. `RAYLIBGAME_FLUID_NOEVAP=1` silently disables the dry pass, soak included
(`water.gotcha-fluid-soak-dry`).
