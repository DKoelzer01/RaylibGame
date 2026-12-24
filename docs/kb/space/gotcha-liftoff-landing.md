---
id: space.gotcha-liftoff-landing
title: A slow lift-off was counted as a landing
kind: gotcha
area: space
topics: [rocket, landing, contact]
sources: [src/space/rocket.cpp:FlightStep, src/space/rocket.cpp:Rocket_LoadLine, "#93", "#92"]
paths: [src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: reviewed
---
**Symptom (#93, closed):** a rocket lifting off slowly (TWR under about 2) was put back on its pad at once: the contact
test saw it touching the ground at low speed and called `Land`.

**Cause:** just after `Launch` the rocket still overlaps the pad surface, and "slow and upright on the ground" is also
the description of a landing.

**Fix (in `FlightStep`):** no contact test while `flightTime < 1.0` s, and a rocket climbing faster than 0.3 m/s is
never landing. A loaded flight sets `flightTime = max(saved, 2.0)` so a load in orbit skips the grace period.

**The opposite bug (#92, closed):** after a splashdown the rocket hovered on the sea, because only terrain counted as
ground; the sea (`seaLevelRadius`) is now a surface.

Do not: remove the climb test when changing contact; test a change with a TWR 1.2 rocket and a sea landing.
