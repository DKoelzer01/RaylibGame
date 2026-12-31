---
id: ui-ux.gotcha-realtime-wait-budget-on-clock
title: "realTime scenario waits: c.clock for wall-time waits, c.t for windows on sim-timed effects"
kind: gotcha
area: ui-ux
topics: [scenarios, testing]
sources: ["src/space/scenario.cpp", "src/space/scenario.h", "#3480", "#3893", "#4825"]
paths: [src/space/scenario.cpp, src/space/scenario.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zq
status: draft
---
In a realTime scenario, measure the scenario's internal waits on c.clock and take the baseline where the wait starts. In src/space/scenario.cpp, c.t counts raw sim seconds since the step began ((SimTick - R.stepTick) / kSimHz) and includes sim time held by world work; c.clock = c.t - R.stepHeld leaves the held time out. stepHeld grows while a loading screen ran or the world is not idle, and in a realTime scenario or a `waitingForWall` step by the sim seconds above the wall seconds. So a c.t budget whose baseline is left at the step's 0.0 can spend its allowance on world-build sim time before a wall-time wait such as a socket join starts. 

**Not for sim-timed effects.** While the world is busy (loading or not `WorldIdle`) `stepHeld` takes the whole sim delta, also in a realTime scenario; while it is only not `WorldIdle`, c.clock stands still although burn ticks, projectiles, cooldowns and timers go on. A window that bounds such an effect (for example damage between two values 1 s after a cast) then spans more sim time on a loaded runner and overshoots. Stamp the event in c.t and compare c.t - t0 (#4825, `tests/scenarios/magic_spell_players.h`). Keep c.clock for wall-time waits and fail timers.

Related: ui-ux.gotcha-scenario-clock-restarts-per-step, ui-ux.gotcha-sim-deadline-vs-wall-work.
