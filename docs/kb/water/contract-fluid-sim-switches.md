---
id: water.contract-fluid-sim-switches
title: Every env read in the fluid sim files is in the Fluid_SimSwitches allowlist
kind: contract
area: water
topics: [fluids, env, testing]
sources: [src/engine/fluid.cpp:Fluid_SimSwitches, docs/notes/fluid-sim-switches.md]
paths: [src/engine/fluid.cpp, docs/notes/fluid-sim-switches.md]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
`Fluid_SimSwitches()` (fluid.cpp) lists every environment switch the two fluid sim files read; the FluidSimSwitchAudit
unit test (fluid.cpp unit-test block) fails when a read is missing, and docs/notes/fluid-sim-switches.md is the human
copy. A new sim-affecting `getenv`/`EnvFlag` read goes in both. Scope: the audit parses code only - every read must be in `Fluid_SimSwitches()` or the test's `kNonSim` array (draw-only, logging, diagnostics, or a perf-path A/B whose identity is claimed in a comment or covered by a test; `RAYLIBGAME_FLUID_RING_TRIM` is one). The docs row is convention; the test never reads it. The test also fails on a stale `Fluid_SimSwitches()` entry that neither file reads. Consequence: the `EnvFlag`/`EnvFlagOr`/`getenv` read of a sim switch must live in fluid.cpp or fluidkernel.cpp; the audit scans only those two files, so a read in a header or another file is invisible to it.

The audit matches READ CALLS, not name prefixes: several sim-affecting switches carry no `RAYLIBGAME_` prefix
(`FLUID_COLUMNS`, `FLUID_NOADVECT`, `FLUID_ADVECT_Q`, `FLUID_COL_QUARTER`) and are still listed. Do not infer
"unprefixed = not sim-affecting."

Sim-affecting switches are not lockstep-gated (`water.invariant-cpu-settle-net-current`); env agreement is part of
the MP handshake (#333). `RAYLIBGAME_FLUID_DIAG=1` floods stdout with per-brick `[fluid-diag]` lines - never serve
as a code_worker test_cmd. `RAYLIBGAME_FLUID_NOEVAP=1` silently disables the dry pass, soak included
(`water.gotcha-fluid-soak-dry`).
