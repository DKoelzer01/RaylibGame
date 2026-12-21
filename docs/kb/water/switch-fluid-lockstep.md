---
id: water.switch-fluid-lockstep
title: RAYLIBGAME_FLUID_LOCKSTEP: the water keeps the game's clock (every scenario sets it)
kind: switch
area: water
topics: [fluids, env, determinism, scenarios]
sources: [src/engine/fluid.cpp:Fluid::Update, src/engine/fluid.cpp:GpuInit, src/space/scenario.cpp, "#680", "#747", "#814", "docs/notes/testing.md"]
paths: [src/engine/fluid.cpp, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
`RAYLIBGAME_FLUID_LOCKSTEP`, `EnvFlag`: off in play. The scenario harness sets it to `1` for **every** scenario, then
applies the scenario's `env` (`src/space/scenario.cpp`), so a scenario can turn it off again.

On:
- ticks follow `SimTime()` (one per 25 ms of sim time), not accumulated frame time;
- the frame waits for the step, so what a frame reads is that tick's water;
- GPU mode runs `RunJob` inline on the main thread and reads each dispatch back synchronously; the solver-flow
  readout for drawing (`G.realFlow`) is off, and `steady` bricks never happen;
- "fluid lockstep: N waits" prints every 40 waits.

Off (play): a tick that cannot start because the last job still runs waits; at most 8 ticks are caught up.

Use: any measurement that must repeat. Two identical lockstep runs must give identical results (#814).
Related test switches: `RAYLIBGAME_FLUID_NOEVAP=1` (no drying, for volume accounting), `RAYLIBGAME_FLUID_TRACE=1`
(parity trace), `RAYLIBGAME_FLUID_SITE_BRICKS=N`, `RAYLIBGAME_FLUID_GSCALE=<s>`.

Tick grid (#3427, #3440): the grid (1/40 s) restarts per scenario step. `Fluid::LockstepAnchor()` (fluid.h) sets the origin
to the current sim time; tick = floor((SimTime() - origin) / kTickSeconds + 1e-9); `src/space/scenario.cpp` calls it where
each step starts. Before, the grid was absolute and a step began on a frame that depends on wall-clock world work, so the
same pour landed on a different tick. In scenarios `c.t` / `c.T` come from tick counts (`(SimTick() - R.stepTick) / kSimHz`),
not SimTime differences. Rule: compare `c.t` to a frame-aligned time with a margin, `c.t >= nextPour - 1e-6` (as
`fluid/displaced` and `fluid/film-view` do); other fluid scenarios with that pattern are deterministic but may pour every
7 frames instead of 6.
