---
id: core.subsystem-sim-clock
title: The sim clock: fixed 60 Hz steps, gSimTick, SimTime in seconds
kind: subsystem
area: core
topics: [sim-clock, determinism, timing]
sources: ["src/engine/simclock.h", "#315"]
paths: [src/engine/simclock.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
The simulation clock (src/engine/simclock.h, #315, multiplayer phase 1): gameplay runs in fixed steps of `SimDt()` = 1/60 s. `kSimHz` is a `constexpr int` = 60; `gSimTick` is an `inline long long` counting steps run since start; `SimTime()` returns `(double)gSimTick / kSimHz`, sim seconds as a double. The game loop drives the clock around each step (the loop calls SimClock_EndStep after each step; see the simclock.h header comment).

Why: gameplay is deterministic per tick, so gameplay timers (cooldowns, AI, spawns) count SimTime(), never the wall clock; wall time is for presentation and scenario timeouts only.

Do not drive gameplay timers from GetTime() or wall-clock seconds in sim code: read SimTime() or gSimTick. Do not increment gSimTick outside a sim step.
