---
id: space.invariant-one-rocket
title: "There is one rocket: rocket.cpp state is per process"
kind: invariant
area: space
topics: [rocket, state, reset, saves]
sources: [src/space/rocket.cpp:Rocket_Reset, src/space/rocket.cpp:Rocket_Save, src/space/rocket.h, "#1860", "#336"]
paths: [src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 fact-check
status: reviewed
---
All flight state (state, com, vel, rotation, throttle, flightTime, warp, autopilot, damage, the frame state)
is file-level in an anonymous namespace of `src/space/rocket.cpp`; fuel, air and part damage are on the rocket's plot. The API has no rocket handle: `Rocket_Boarded()`,
`Rocket_Telemetry(world)`, `Rocket_SetThrottle(...)` all mean "the rocket". Only one rocket flies; others are plots on pads.

`Rocket_Reset()` clears state, vehicle id, pad, throttle, autopilot, frame validity, warp, temperatures, overheat,
map view, flightTime, landings, damage, lastTouchdown, peak altitude and the sounding-rocket
latch on a new world or load (#1860, low bugs of 2026-11-26). It does not clear com, vel, rotation or the autopilot target. Unit test
`RocketReset.ClearsPerFlightState` checks the per-flight values from warp on (not throttle or autopilot).

If broken: a new file-level variable that `Rocket_Reset` does not clear leaks from one world into the next (a loaded
game starts with the old throttle, warp or autopilot).

Several rockets are open work (#336, MP: vehicles, rockets and stations with several players): a refactor.
