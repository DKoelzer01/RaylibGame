---
id: space.invariant-one-rocket
title: "One rocket flies; flight state is per process, one record per vehicle"
kind: invariant
area: space
topics: [rocket, state, reset, saves]
sources: [src/space/rocket.cpp:Rocket_Reset, src/space/rocket.cpp:Rocket_Save, src/space/rocket.h, "#1860", "#336"]
paths: [src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 fact-check
status: reviewed
---
All flight state (state, com, vel, rotation, throttle, flightTime, warp, autopilot, damage, the frame state)
is file-level in an anonymous namespace of `src/space/rocket.cpp`;
fuel, air and part damage are on the rocket's plot. Flight state is one `FlightState` record per vehicle: `flights`
is a `std::map<uint64_t, FlightState>` keyed by the vehicle body's Planetoid id (0 is the boarded pad rocket, which has no
vehicle body yet). `activeId` names the boarded flight, else the last launched one, and `Flight()` returns its record.
The API has no rocket handle: `Rocket_Boarded()`, `Rocket_Telemetry(world)`, `Rocket_SetThrottle(...)` all mean the
active flight. Only one rocket flies; others are plots on pads or vehicles whose records are inactive.

Only the active flight is simulated (`Rocket_Update` steps `Flight()`) and saved (`Rocket_Save` writes `Flight()` and
nothing else). Inactive bodies stay frozen, and their records are not written to a save, so a load starts without them.
Boarding a pad rocket while a vehicle flies keeps that vehicle's record (`BoardPad` moves the active flight to key 0);
launch, landing and docking move the active record to its new key (`SetActiveKey`), and a reference to it stays valid.

`Rocket_Reset()` clears the whole map and `activeId` on a new world or load (#1860, low bugs of 2026-11-26; #336), so
every record goes: state, vehicle id, pad, throttle, autopilot, frame validity, warp, temperatures, overheat, map view,
flightTime, landings, damage, lastTouchdown, com, vel and rotation. Unit test `RocketReset.ClearsPerFlightState`
covers the reset.

If broken: a new file-level variable outside `flights` that `Rocket_Reset` does not clear leaks from one world into the
next (a loaded game starts with the old throttle, warp or autopilot). A new field of `FlightState` is cleared by the map
clear without any change to `Rocket_Reset`.

Several rockets are partly done (#336): records are per vehicle and only the active one flies and saves. Multiplayer
(vehicles, rockets and stations with several players) is open work: a refactor.
