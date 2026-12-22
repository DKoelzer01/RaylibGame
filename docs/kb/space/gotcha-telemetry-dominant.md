---
id: space.gotcha-telemetry-dominant
title: Rocket telemetry measures against the strongest pull, not the frame body
kind: gotcha
area: space
topics: [rocket, telemetry, frames, hud]
sources: [src/space/rocket.cpp:Rocket_Telemetry, src/space/rocket.cpp:Dominant, src/space/rocket.cpp:DrawOrbitMap, src/space/rocket.h:RocketTelemetry]
paths: [src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: reviewed
---
**Trap:** `Rocket_Telemetry` and the orbit map (`DrawOrbitMap`) measure against `Dominant()`, the body (not a vehicle or flat
one) pulling hardest. With frames on (default; `RAYLIBGAME_FRAMES=0` turns them off) the flight runs in the frame
`Frames_Choose` picked, and near a sphere-of-influence edge the two can differ. So HUD body, altitude, apoapsis and periapsis
can switch from Terra to Luna at another moment than the frame.

**Who uses which:** `Dominant()`: telemetry, orbit map, autopilot key's mode choice, warp check, flight camera's up.
`FlightBody()` (the frame's body when framed, else `Dominant()`): `RunAutopilot`, `Rocket_DeployStation`, render interpolation.

**What to do:** in tests, read the frame with `Rocket_TestState(com, vel, &frameRef)` for frame questions (as `rocket/soi-trip`
does), telemetry for what the HUD shows. Frame rules: `water.body-frames`.

Warp check uses `Dominant()` because a nearby station as frame body read as ground ~14 m away (#3504).
