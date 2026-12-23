---
id: space.invariant-frame-switch-last-substep
title: A rocket changes body frame only at the end of a step's last substep
kind: invariant
area: space
topics: [rocket, frames, substeps]
sources: [src/space/rocket.cpp:FlightStep, src/space/rocket.cpp:Rocket_Update, "docs/notes/incidents.md#Recurring patterns", "#1457", "#1460"]
paths: [src/space/rocket.cpp, src/engine/frames.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: reviewed
---
`advanceBodies` and `Station_Update` move the bodies to the END of the step before `Rocket_Update` runs its substeps. So during the
substeps the body poses are already one step ahead of the rocket.

With frames on (the default), `FlightStep(world, h, input, stepEnd)` therefore calls `Frames_Choose` / `Frames_Convert` only when `stepEnd` is true
(the last substep), the one instant where the rocket's time and the bodies' time agree. State written from outside
(launch, bounce, load, test) is also re-seeded into the frame only at the last substep. The exception is a load of a save with a
`rocket_frame` line (frames on): `Rocket_LoadLine` restores the frame state itself, and the next step continues on it without re-seeding.

If broken: the rocket jumps at a frame switch. Measured before the rule: 16 m, 13 m and 7.5 m (incidents.md,
recurring pattern 4). Scenario `rocket/soi-trip-pose` fails: it allows a jump of 0.001 m at a switch.

The same rule for any new state conversion: convert at one consistent instant.
