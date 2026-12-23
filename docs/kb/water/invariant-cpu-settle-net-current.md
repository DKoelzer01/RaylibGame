---
id: water.invariant-cpu-settle-net-current
title: "Settle and steady are different: the CPU path marks steady too (#674)"
kind: invariant
area: water
topics: [fluids, settle, steady, lockstep]
sources: [src/engine/fluid.cpp:publishBrick, src/engine/fluid.cpp:SteadyNet, src/engine/fluidkernel.cpp:colPair, "#674", "#660", "#333"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w1
status: draft
---
Settle = the brick sleeps (`idle` set past `kSleepSteps`). Steady = the publish flag `Brick::steady`: the settle window
found a net current, so it does not settle the brick; `Touch` resets both. Nothing reads `steady` to keep a brick awake:
the idle count and flat sleep do not check it.

The steady rule lives in `publishBrick` (fluid.cpp), gates per settle window: drift within `2 * kSettleDiff` of
the `check` snapshot for `kSettleSteps` steps (`kSettleDiff` scales with `WaterField::CellSize()` - read the formula
there, never pin a number); `flowing`; net current - mean over the NONZERO window columns (`winCol`) - reaching
`SteadyNet()`; and volume held (`statVolume + statOther`, source cells excluded); and not lockstep. `SteadyNet()` reads
`RAYLIBGAME_STEADY_NET` and the lockstep flag once, on first use (#5525): a scenario's env counts, a later setenv does not. `flowing` is "the window had ticks" AND the net current;
a spreading sheet dilutes net current, so a flat puddle can fail the gate while a channel passes.

Since #674 the guard is `!lockstep` only - "steady is gpuMode-only" is wrong. A steady brick changes nothing on CPU
beyond stats, the census and `Fluid::SteadyAt`.

The settle branch (settled -> inactive, faces and carry cleared, `zeroFaces`, colFlow zeroed) runs in lockstep too.
With `RAYLIBGAME_FLUID_LOCKSTEP` set, `SteadyNet()` is pinned to 5 cm/s and `RAYLIBGAME_STEADY_SNAPSHOT` is ignored;
both are still listed in `Fluid_SimSwitches` (#333).

`Asleep()` is not a done condition: ticks keep advancing while every brick sleeps (a drying film sets work). Wait on
the brick's state, not on the world being quiet.
