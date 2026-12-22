---
id: space.rocket-flight
title: How a rocket launches and flies (Launch, FlightStep)
kind: subsystem
area: space
topics: [rocket, flight, physics, frames]
sources: [src/space/rocket.cpp:Launch, src/space/rocket.cpp:FlightStep, src/space/rocket.cpp:LaunchWanted, src/space/rocket.cpp:Rocket_Update, src/engine/world.cpp:Planetoid::Planetoid, "#1857", "#315", "#1457"]
paths: [src/space/rocket.cpp, src/space/rocket.h, resources/data/ship_parts.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 fact-check
status: reviewed
---
**State.** `rocket.cpp` keeps one rocket in an anonymous namespace: `state` (`RocketState::None / OnPad / Flying`),
centre of mass `com` (DVec3, m), `vel` (m/s), rotation, angular velocity, throttle, fuel (kg), `flightTime` (s).

**Launch.** `LaunchWanted(throttle, ready, thrust, mass, surfaceGravity, ascentAutopilot)` is the one launch decision
per step (#1857): `ready` and (ascent autopilot, or throttle > 0 and throttle x thrust > mass x g). `Launch` then:
- releases the pad plot from its body and gives it to a new `Planetoid` named "rocket" built on an `EmptyField`
  (that constructor sets `vehicle = true`, `surfaceGravity = 0`);
- sets `netId = NetId_Allocate(NetKind::Vehicle)`;
- moves the plot's machines with `Factory::MovePlot`;
- starts `vel` at the body's `surfaceVelocity` (the spin is kept);
- counts quest event "launch" (undocking goes through `Launch`, so it counts too: `space.gotcha-launch-event-undock`).

`Launch` does nothing but a toast if `Contraption_ReleasePlot` refuses (a drive on the plot is extended or moving).

Trap: `PlotSet::plotFor` adds a part placed within reach to an existing plot, so a ground pad built by a rocket can be in
the rocket's own plot. Launch releases the WHOLE plot into the vehicle, so those pad parts fly with it; there is no plot
split. A rule about "a pad under the rocket" must scan the rocket's own plot too (`LaunchPadBelow` does).

**A step.** `Rocket_Update` splits `dt` into `ceil(dt / kMaxStep)` substeps, `kMaxStep = 1/120 s`. `FlightStep(world,
h, input, stepEnd)` is semi-implicit Euler:
- steering (needs a working guidance computer): autopilot turns at up to `kTurnAccel = 1.2 rad/s^2` and `kTurnRate = 0.7 rad/s`, each
  times the number of computers (counted up to 2); manual keys add 1.2 rad/s^2 with no rate cap; no input damps the spin;
- fuel burn = thrust / (isp x `kG0`) x h, `kG0 = 9.80665`;
- gravity: frames path `Frames_Acceleration(bodies, frame)`; global path `GravityAt` (floats, render space);
- drag only on a planet with air below `kAirTop = 35,000 m`: density `1.2 x exp(-alt / 4000)` kg/m^3, Cd 0.8, area =
  max(1, cells x cell size^2 x 0.25) m^2;
- heating and contacts: `space.rocket-touchdown`.

**Frames path** runs when `Frames_On()` and the rocket's frame state is valid. The frame is re-chosen only on the last
substep (`space.invariant-frame-switch-last-substep`). If something outside wrote `com`/`vel` (launch, bounce, load, a
test; detected as a move over 1e-6 m or 1e-4 m/s), that step flies the global path and the frame state is seeded again
after it.

**Drawing.** `Rocket_View` draws the vehicle between steps, relative to the flight body (#315).

Why substeps: at 100x warp one frame covers seconds of flight; a fixed small step keeps orbits closed (`rocket/orbit-closure`
gates the drift over 10 orbits at 45 km under 600 m).

Do not: read the vehicle body's `worldPos` as the rocket's position inside a step (it lags, `space.gotcha-dock-lag`);
use `com`. Do not change the air numbers in one place only: `worldprofile.h` declares air per world, but `rocket.cpp`
still uses its own constants. The worldprofile.h comment says they move
onto `WorldProfile::airTop`, `airScaleHeight`, `airDensity` with Plan 11 F5 (#667). Until then every body with a
non-`moon` `PlanetField` flies with the same air.
