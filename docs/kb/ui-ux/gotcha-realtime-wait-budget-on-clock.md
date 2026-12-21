---
id: ui-ux.gotcha-realtime-wait-budget-on-clock
title: "A realTime scenario's internal wait budget: baseline where the wait starts, on c.clock"
kind: gotcha
area: ui-ux
topics: [scenarios, testing]
sources: ["src/space/scenario.cpp", "src/space/scenario.h", "#3480", "#3893"]
paths: [src/space/scenario.cpp, src/space/scenario.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zq
status: draft
---
In a realTime scenario, measure the scenario's internal waits on c.clock and take the baseline where the wait starts. In src/space/scenario.cpp, c.t counts raw sim seconds since the step began ((SimTick - R.stepTick) / kSimHz) and includes sim time held by world work; c.clock = c.t - R.stepHeld leaves the held time out. stepHeld grows while a loading screen ran or the world is not idle, and in a realTime or wallWait scenario by the sim seconds above the wall seconds. So a c.t budget whose baseline is left at the step's 0.0 can spend its allowance on world-build sim time before a wall-time wait such as a socket join starts. Related: ui-ux.gotcha-scenario-clock-restarts-per-step, ui-ux.gotcha-sim-deadline-vs-wall-work.
