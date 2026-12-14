---
id: water.invariant-cpu-settle-net-current
title: Settle and steady are different: the CPU path marks steady too (#674)
kind: invariant
area: water
topics: [fluids, settle, steady, lockstep]
sources: [src/engine/fluid.cpp:publishBrick, src/engine/fluid.cpp:kSteadyNet, src/engine/fluidkernel.cpp:colPair, "#674", "#660", "#333"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
Settle = the brick sleeps (`idle` up to `kSleepSteps`). Steady = the publish flag `Brick::steady`: a steady brick
KEEPS TICKING (never sleeps, #660); `Touch` resets both.

The steady rule lives in `publishBrick` (fluid.cpp), four gates per settle window: drift within `2 * kSettleDiff` of
the `check` snapshot for `kSettleSteps` steps (`kSettleDiff` scales with `WaterField::CellSize()` - read the formula
there, never pin a number); `flowing`; net current - mean over the NONZERO window columns (`winCol`) - reaching
`kSteadyNet`; and volume held (`statVolume`, source cells excluded). `kSteadyNet` is a static-initialised lambda
reading `RAYLIBGAME_STEADY_NET`: setenv after init is too late. On CPU `flowing` reduces to "the window had ticks";
a spreading sheet dilutes net current, so a flat puddle can fail the gate while a channel passes.

Since #674 the guard is `!lockstep` only - "steady is gpuMode-only" is wrong. A steady brick changes nothing on CPU
beyond stats and the `SteadyAt` publish.

A steady brick keeps ticking. Only the GPU readback sampler (fluid.cpp ~2497-2534) thins its readback to once every
`kSteadySampleTicks`, staggered by brick slot: code that assumes fresh per-tick GPU cell data from a steady brick is wrong
between samples. The CPU kernels never read `steady` (fluidkernel.cpp), so a CPU steady brick runs every substep and
republishes every tick - no thinning on CPU. Steady bricks never
accumulate an idle count, so idleness never makes one an LOD candidate.

Not lockstep-gated either: the settle branch (settled -> inactive, faces and carry cleared, `zeroFaces`, colFlow
zeroed) runs on every machine, so `RAYLIBGAME_STEADY_NET` / `RAYLIBGAME_STEADY_SNAPSHOT` change the sim even inside a
lockstep session - env agreement is part of the MP handshake (#333).

`Asleep()` is not a done condition: ticks keep advancing while every brick sleeps (a drying film sets work). Wait on
the brick's state, not on the world being quiet.
