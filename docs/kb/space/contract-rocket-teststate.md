---
id: space.contract-rocket-teststate
title: Rocket_TestSetState leaves the rocket coasting: throttle 0, autopilot Off, needs Flying
kind: contract
area: space
topics: [rocket, scenarios, warp]
sources: [src/space/rocket.cpp:Rocket_TestSetState, src/space/rocket.h, tests/scenarios/rocket_frames.cpp, "#3704"]
paths: [src/space/rocket.cpp, src/space/rocket.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`bool Rocket_TestSetState(const DVec3& com, const Vector3& vel)` (`src/space/rocket.cpp`, declared in `rocket.h`) returns false
unless the rocket state is `Flying`; otherwise it writes com and vel and sets throttle 0, autopilot Off, angVel 0, flightTime
2.0 and `interpValid = false`. A scenario that places the rocket with it (`tests/scenarios/rocket_frames.cpp`, the orbit
closure scenario) therefore gets a coasting rocket at once. With throttle 0 and altitude above `kAirTop` (35,000 m),
`Rocket_Update` keeps any warp level set by `Rocket_SetWarp`, and `Rocket_Warp()` returns `kWarps[level]` while Flying (level
6 = 100x). The counterpart `Rocket_TestState(com, vel, frame, framePos)` reads the global com/vel and is true while Flying.
