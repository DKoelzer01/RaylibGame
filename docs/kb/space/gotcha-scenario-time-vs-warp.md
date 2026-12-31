---
id: space.gotcha-scenario-time-vs-warp
title: "Scenario c.T counts sim seconds, not physics seconds: warp schedules run in real time"
kind: gotcha
area: space
topics: [scenarios, warp, rocket]
sources: [src/space/scenario.cpp, src/space/main.cpp, tests/scenarios/rocket_frames.cpp, "#3704"]
paths: [src/space/scenario.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 kbpilot
status: draft
---
`ScenarioCtx::T` (and `t`) is `(SimTick() - simStartTick) / kSimHz` (`src/space/scenario.cpp`): sim-tick seconds. Time warp
multiplies only the dt handed to the systems (`main.cpp`: `advanceBodies` gets simDt x timeScale x gDebugTimeScale x
`Rocket_Warp()` + timeSkip; the boarded `Rocket_Update` gets simDt x timeScale x `Rocket_Warp()`). A step scheduled on `c.T`
thus waits unwarped seconds while physics runs warp times faster: a 0.5 s window at warp level 6 (100x) spans 50 s of orbit,
and "hold 20 s at warp 6" is 2000 physics s. `rocket/orbit-closure` counts orbits as `(c.T - S.t0) * Rocket_Warp() /
S.period`. Express warp schedules and sampling windows in `c.T`, and remember the physics time each window spans (Luna's pull
moves the orbit about 400 m over 10 orbits, so a 50-physics-s window can move the radius by metres, not centimetres).
