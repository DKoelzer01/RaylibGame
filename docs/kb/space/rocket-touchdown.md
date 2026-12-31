---
id: space.rocket-touchdown
title: Touchdown, crash damage, re-entry heat and repairs
kind: subsystem
area: space
topics: [rocket, landing, damage, heat]
sources: [src/space/rocket.cpp:FlightStep, src/space/rocket.cpp:Land, src/space/rocket.cpp:Heat, src/space/rocket.h:Rocket_UseRepairKit, resources/data/ship_parts.txt, "#92", "#93"]
paths: [src/space/rocket.cpp, resources/data/ship_parts.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: reviewed
---
**Contact** is tested in `FlightStep`:
- ignored for the first 1.0 s of `flightTime` (a load sets `flightTime` to at least 2.0 s);
- the sea counts as a surface (`seaLevelRadius`; #92, a rocket hovered on the sea after splashdown);
- climbing faster than 0.3 m/s is never a landing (#93, `space.gotcha-liftoff-landing`).

**Outcome.** Safe speed = 4 + 1.5 x min(4, working legs) m/s (10 m/s with four legs). If the tilt is under 35 degrees
or the speed under 3 m/s the rocket settles:
- speed over 2.5 x safe: crash; legs take 1.0 damage, engines 0.7;
- speed over safe: hard landing; legs take 0.6;
- then `Land`. Otherwise it bounces, and a bounce faster than the safe speed damages parts too (crash-level above
  2.5 x safe).

**`Land(world, body)`** finds the ground by marching the body's density from +30 m to -60 m in 0.1 m steps
(`densityAt >= ISO_LEVEL`, or below sea level), gives the plot back to the body upright, lays a foundation under parts
with no cell below (`BuildTool_LayFoundation`),
removes the vehicle from `world.objects`, sets `RocketState::OnPad`, adds one to `landings` and counts quest event
"rocket_landed".

**Heat.** In air (not over a moon, below 35 km) temperature rises by `7e-6 x sqrt(density) x speed^3` per second; it
cools by `0.2 x (T - 20)` per second. `Heat`: the
leading part past its limit for 1.5 s takes 0.25 damage (a cockpit stops at 0.9). Limits are the `heat` lines of
`ship_parts.txt`, for example engine 1,600 C, tank 1,100, cockpit 1,200, guidance 700, heat_shield_tile 3,000, planks 250;
900 for an item with no line. `Rocket_MaxTemperature()` reads the peak.

**Damage and repair.** Part damage is 0..1 (`Rocket_DamagePart`); its effect on thrust, steering and tanks is in
`space.rocket-stats`. `Rocket_UseRepairKit()` repairs the most damaged part by 0.5: on the boarded or flying rocket first, else on the
nearest damaged plot within 12 m on `player.nearest`.
Destroyed parts stay attached and stop working (user ruling, `space.decision-space-rulings`).

Why the sea is a surface: the density march finds no ground in open water, so the rocket never landed.

Do not: delete a destroyed part from the plot; lower the 1.0 s contact grace without running `--test-rocket` on both
seeds (`space.test-map-benches`).
