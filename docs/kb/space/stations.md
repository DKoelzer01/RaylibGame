---
id: space.stations
title: "Stations: deploy, the orbit on rails, docking and fuel"
kind: subsystem
area: space
topics: [station, orbit, docking, kepler]
sources: [src/space/station.cpp:Station_Create, src/space/station.cpp:Station_Update, src/space/rocket.cpp:Rocket_DeployStation, src/space/rocket.cpp:Rocket_Dock, src/space/rocket.cpp:Rocket_Undock, src/space/rocket.cpp:Rocket_DrawHUD, src/space/dockaid.h:ComputeDockAid, "#1275", "#1460"]
paths: [src/space/station.cpp, src/space/station.h, src/space/rocket.cpp, src/space/dockaid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
**Founding.** `Rocket_DeployStation()` needs a `PartType::StationCore` aboard and a bound orbit with periapsis of at
least 30 km. It calls `Station_Create(Scene&, Planetoid& parent, DVec3 pos, Vector3 vel, Quaternion rot, float extent)`
with extent 6.0 m. Spare fuel, up to 1,500 kg, stays in the core. Quest event "station".
`Station_Create` makes a body with an empty `PlotSet`. `Rocket_DeployStation` moves the StationCore off the rocket into a
new plot at origin {0,0,0}, so a freshly deployed station's first plot holds only the core; later modules need not leave
it alone. Scenarios calling `Station_Create` directly get no core.

**The body.** A `Planetoid` named "station" on an `EmptyField`, `netId = NetId_Allocate(NetKind::Station)`,
`freeFall = true`. `Station_Create` returns nullptr when the state is not a bound orbit (energy >= 0, radius under
1 m, or no angular momentum).

**The orbit** is not integrated. Position and velocity become Kepler elements round the parent (eccentricity capped at
0.99); `Station_Update(world)` solves Kepler's equation (10 Newton iterations) from the world clock and sets
`worldPos`, `linearVelocity` and `freeFallAcc`. It is two-body: only the parent pulls. Stations do not spin.
`Station_Update` runs after `advanceBodies` and before the player and the rocket.

**Docking** (the Dock key: dock if `Station_Nearest(world, com, 400)` finds one, else deploy). `Rocket_Dock()` needs
the station's nearest part within `kDockRange = 40 m` of the rocket's centre of mass and a relative speed of at most
`kDockSpeed = 2 m/s`. The rocket's plot joins the station body. Quest event "dock". `Rocket_Undock()` is a `Launch`
from the station body; a station has `surfaceGravity` 0, so any throttle while docked also launches
(`space.gotcha-launch-event-undock`). The 400 m of `Station_Nearest` is to the station centre, the 40 m to a part. `Rocket_TransferFuel(kg)`: positive into the rocket; the key moves 500 kg.

**The aid.** The HUD shows range, relative and closing speed, closest approach and time for a station within 2,000 m
(`ComputeDockAid`), green when `Rocket_Dock` would succeed. Manual docking with aids is the user's ruling; no autopilot
docking yet (`space.decision-space-rulings`).

**Other API:** `Station_Is(body)`, `Station_Count()`, `Station_Orbit(index, ap, pe)`, `Station_Reset()`.

Why rails: an exact orbit cannot drift at 100x warp, and a station needs no substeps.

Do not: expect a station to feel Luna or to change orbit (no thruster yet, #1275); treat `vehicle == true` as "a
rocket" (`space.gotcha-vehicle-flag`). Air and doors: `space.station-air`. Saves: `space.contract-saves`.
