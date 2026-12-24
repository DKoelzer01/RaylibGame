---
id: space.rocket-autopilot
title: "The rocket autopilot: Ascent, Circularize, Deorbit, Land"
kind: subsystem
area: space
topics: [rocket, autopilot, landing, orbit]
sources: [src/space/rocket.cpp:RunAutopilot, src/space/rocket.h:RocketAutopilot, src/space/rocket.h:Rocket_SetAutopilot, src/space/rocket.cpp:Rocket_Update, "#75", "#1276"]
paths: [src/space/rocket.cpp, src/space/rocket.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b fact-check
status: reviewed
---
`enum class RocketAutopilot { Off, Ascent, Circularize, Deorbit, Land }`. Set with
`Rocket_SetAutopilot(mode, targetAltitude = 45000.0)` (m). `RunAutopilot` in rocket.cpp steers and sets the throttle
each substep.

- **Ascent:** a gravity turn to the east. Pitch = clamp(sqrt((altitude - 200) / 30,000), 0, 1) x 1.35 rad. The engine
  cuts when the apoapsis reaches the target; above 0.6 x target the mode becomes Circularize.
- **Circularize:** points prograde along the horizon and burns while the vertical speed is under 25 m/s and the nose
  is aligned; when the periapsis is at least target - 6,000 m the autopilot turns Off.
- **Deorbit:** burns retrograde until the periapsis is below -15 km, then Land.
- **Land:** follows a braking curve that uses 30% of the spare thrust (thrust beyond weight); the last 30 m are slow. On
  a body with air (a `PlanetField` that is not a moon), above 12 km over the ground it coasts retrograde and burns
  only when falling faster than 0.8 x the target speed (#75, landing autopilot runs out of fuel). On
  an asteroid the ground is taken as 0.72 x radius.

**The autopilot key** (aboard, in `Rocket_Update`) turns a running autopilot Off; otherwise it picks a mode from
telemetry (the `Dominant()` body): flying with periapsis above 30 km -> Deorbit; flying, more than 300 m over the
ground and falling -> Land; else Ascent to 45 km. An Ascent autopilot also launches a ready
rocket from the pad (`LaunchWanted`).

**Works on Luna:** scenario `rocket/luna-landing` starts 3 km over Luna, runs Land, and requires touchdown on Luna
under 5 m/s with 0 damage (#1276).

**Telemetry** (`RocketTelemetry`, from `Rocket_Telemetry(world)`): altitude, groundAltitude, verticalSpeed,
surfaceSpeed, orbitalSpeed, apoapsis (negative = escaping), periapsis, fuel, throttle, twr, body, autopilot, landings,
lastTouchdown, damage. Its body is the strongest pull, not the frame body (`space.gotcha-telemetry-dominant`).
The HUD writes "IN ORBIT" when the periapsis is above `kRocketOrbitAltitude` (rocket.h, #3693: raised off the air top so orbit is claimed above the frame up-switch, 1.05 x the altitude line, frames.cpp).

Why 45 km: Terra's air ends at 35 km (`kAirTop`), so an orbit must stay above it.

Do not: tune the constants against one body only; the same code lands on Terra (air, 5.9 m/s^2) and Luna (no air,
0.98 m/s^2). There is no docking autopilot (ruled for later, `space.decision-space-rulings`).
