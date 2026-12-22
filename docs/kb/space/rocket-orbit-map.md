---
id: space.rocket-orbit-map
title: The orbit map (DrawOrbitMap, the Map key)
kind: subsystem
area: space
topics: [rocket, orbit, map, hud, ui]
sources: [src/space/rocket.cpp:DrawOrbitMap, src/space/rocket.cpp:Rocket_DrawHUD, src/space/rocket.h:Rocket_MapView, src/space/rocket.h:Rocket_SetMapView, src/space/rocket.cpp:Dominant, src/space/rocket_test.cpp:RocketTest_Update]
paths: [src/space/rocket.cpp, src/space/rocket.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 fact-check
status: reviewed
---
**What it is.** A 2D picture of the rocket's orbit, drawn instead of the flight HUD while the map view is on. The Map
key (`Act::Map`, M by default) toggles it aboard; `Rocket_MapView()` reads the state, `Rocket_SetMapView(bool)` sets
it (benches use this). `Rocket_Reset` turns it off.

**Reference body.** `Dominant()`: the body with the strongest pull at the rocket, as telemetry
(`space.gotcha-telemetry-dominant`). The orbit is the two-body conic round that body from the current `com` and `vel`;
other bodies' pull is not drawn in.

**How it is drawn.** The view plane is the orbit's own plane, built from the eccentricity vector (toward periapsis)
and its perpendicular. In that plane:
- the body as a disc: blue when it has air, grey otherwise;
- with air, a circle at radius + `kAirTop` (35,000 m);
- the inner and outer circles of each ring from `Rings()`;
- every other body that is not a vehicle and not a promoted ring rock, projected into the plane;
- the orbit path in the palette's good colour (green by default), its bad colour (red) below the surface;
- with a planned burn, the resulting orbit in magenta; with a transfer target, a yellow arc and time of flight;
- periapsis and apoapsis markers with their altitudes in km, and a "you" marker;
- an info line: body name, warp factor, hull temperature, and for a closed orbit (eccentricity between 1e-4 and 1)
  "apoapsis in N s, period N min".

**Tests.** No check reads the map. `RocketTest_Update` (`--test-rocket`) takes one orbit-map screenshot in orbit;
nobody compares it.

**Limits.** Stations and the flying rocket's own body are not drawn (both are `vehicle`,
`space.gotcha-vehicle-flag`), so the map is no help for a rendezvous: the dock aid on the HUD is
(`space.stations`). The planner's keys are raw `IsKeyPressed` in `Rocket_Update`'s `if (mapView)` block: PgUp/PgDn +/-10 m/s prograde,
Backspace clears, `;` cycles the target. `-`/`=` (zoom) and Tab (inventory, which opens even over the map) are taken;
check playerinput.cpp before adding a key.

Why its own plane: an orbit seen edge-on is a line; in its plane the periapsis and apoapsis read directly.

Do not: read orbit numbers for game logic from the map code; use `Rocket_Telemetry(world)`. Do not add input
handling here: keys are read in `Rocket_Update`.
