---
id: water.invariant-cpu-settle-net-current
title: CPU bricks settle via net column current; Brick.steady is gpuMode-only
kind: invariant
area: water
topics: [fluids, cpu-tick, settle, sleep, wake]
sources: [src/engine/fluid.cpp:publishBrick, src/engine/fluid.cpp:kSteadyNet, src/engine/fluid.cpp:kSettleDiff, src/engine/fluid.cpp:kSettleSteps, src/engine/fluid.cpp:SettleDrift, src/engine/fluid.cpp:Touch, "#366", "#855", "#3437", "#1032"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 da2dbf0b
status: draft
---
On CPU `Brick::flowing` starts true (`|| !gpuMode`, src/engine/fluid.cpp:publishBrick): the GPU change count stays 0 there,
so the settle window decides on the current alone. Each publish, after `kSettleSteps` (180 windows = 3 s) of a brick
(src/engine/fluid.cpp:kSettleSteps), `flowing` becomes the mean of its columns' signed currents (`winCol`, cm/s) over the
readbacks (`winColN`, src/engine/fluid.cpp:kSteadyNet: 5 cm/s default, `RAYLIBGAME_STEADY_NET`) being at least
`kSteadyNet`, and the brick settles only with drift <= `kSettleDiff` (16 fill units at 0.25 m cells, #855;
src/engine/fluid.cpp:SettleDrift) and volume within 0.002 m^3 per m^2 of the brick. `Brick::steady` is set only under
`gpuMode && !lockstep` (src/engine/fluid.cpp:publishBrick), so the CPU path never marks a brick steady. A settled brick
leaves the CPU tick list and stops evaporating and flowing until a wake (`Touch`, reclassification:
water.cpu-tick-skipped-bricks).
