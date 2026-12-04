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
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Trap:** `Rocket_Telemetry(world)` and the orbit map (`DrawOrbitMap`) take their reference body from `Dominant()`,
the body whose gravity is strongest at the rocket. With `RAYLIBGAME_FRAMES=1` the flight itself runs in the frame
that `Frames_Choose` picked, and near a sphere-of-influence edge the two can be different bodies for a while.

**How it shows:** `RocketTelemetry::body`, altitude, apoapsis and periapsis switch from Terra to Luna at another
moment than the frame does.

**Who uses which:** `Dominant()`: telemetry, the orbit map, and the autopilot key's choice of mode. `FlightBody()`
(the frame's body when framed, else `Dominant()`): `RunAutopilot`, the warp check, `Rocket_DeployStation`, drawing.

**What to do:** in tests, read the frame with `Rocket_TestState(com, vel, &frameRef, &framePos)` when the question
is about frames (as the `rocket/soi-trip` steps do), and telemetry when it is about what the HUD shows. Frame rules are
Water's (`water.body-frames`).
