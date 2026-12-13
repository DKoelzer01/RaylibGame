---
id: water.switch-fluid-carry
title: FLUID_CARRY, the sub-unit carry for column pairs (on by default)
kind: switch
area: water
topics: [fluids, columns, switches]
sources: [src/engine/fluidkernel.h, "src/engine/fluidkernel.cpp:Pass::colPair", resources/compute/fluid_step.comp, "src/engine/fluid.cpp:Brick::carry", "#2762", "#3381"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluidkernel.h, resources/compute/fluid_step.comp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`FLUID_CARRY` (EnvFlagOr, no RAYLIBGAME_ prefix): **on by default since 2026-12-10 (user ruling)**; `FLUID_CARRY=0` is the old behaviour
(`fluidkernel.h` `Params::carry`). Proposals written before that day say "default off"; they are stale.

Why: in column mode a pair planning under 1 fill unit a substep moved nothing and dropped the fraction, so thin sheets
stalled near 2 cm (5 % slope about 2 cm, 1 % about 4 cm; arithmetic from the #2762 design note, not measured). Unit
tests: `FluidKernel.ThinSheetOnASlopeStalls` (carry off) vs `ThinSheetOnASlopeDrainsWithCarry` (on).

Rule: per pair a signed 16-bit carry, 1/16384 unit, 4 per cell (pair slot k: +x, +y, -x, -y) of the run's bottom cell;
`colPair` adds the plan to it, moves `|acc| >> 14` whole units through the unchanged limiter, keeps the remainder. Early
returns, choked pairs and pairs the pass-3 limiter scales leave 0. CPU `Grid::carry` / `Brick::carry`; GPU `ColCell`
carry01/carry23 in the column scratch (kColBytes 28). It is cleared wherever the face record is (Classify, settle, asleep).
Not saved, not replicated, no kNetProtocol change. It only acts with columns (FLUID_COLUMNS on).
Not done: the rest rule (`q *= 0.5` when dH < 2 and plan < 1) and the dH >= 2 dead band; a basin's quiet with carry on is
unverified. GPU vs CPU agreement is checked only on the runner (`--scenario-parity fluid/flow 400`, `fluid/u-bend 400`).
