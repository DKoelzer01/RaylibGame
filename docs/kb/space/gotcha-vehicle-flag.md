---
id: space.gotcha-vehicle-flag
title: Planetoid::vehicle is true for stations too
kind: gotcha
area: space
topics: [planetoid, station, rocket, frames]
sources: [src/engine/world.cpp:Planetoid::Planetoid, src/engine/world.cpp:NearestPlanetoid, src/engine/frames.cpp, src/engine/player.cpp, src/space/buildtool.cpp:BuildTool_Update, src/space/belttool.cpp:BeltTool_Update, src/space/storage.cpp:Storage_NearbyChests, "#5568", src/space/station.cpp:Station_Is, src/engine/worldtypes.h:Planetoid]
paths: [src/engine/worldtypes.h, src/engine/world.cpp, src/engine/frames.cpp, src/engine/player.cpp, src/space/buildtool.cpp, src/space/belttool.cpp, src/space/storage.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-23 1ab1c0ff coordinator-8
status: reviewed
---
**Trap:** the `Planetoid` constructor that takes an `EmptyField` sets `vehicle = true`, `surfaceGravity = 0` and
`gravityRadius = 1`. A flying rocket, a station and a moving contraption are built with it, so `vehicle` means "a body
made of parts, with no terrain", not "a rocket".

**How to tell them apart:** a station also has `freeFall = true`; `Station_Is(body)` asks the station list; a
contraption has `contraption = true`. frames.cpp skips `vehicle && !freeFall` ("a flying rocket isn't a frame; a station
is"); player.cpp's collision with other bodies also keeps contraptions solid (`vehicle && !freeFall && !contraption`).

**How a mistake shows:** a loop with `if (p->vehicle) continue;` also skips stations. That is right for terrain,
audio, streaming and the ordinary body save (stations are saved by `Station_Save`), and wrong for frames and for
collision with a station. `NearestPlanetoid` (world.cpp) does skip every vehicle body, so it never returns a station.
`Player::update` sets `player.nearest` from it, so aboard a station the build, belt and chest-storage tools
(`BuildTool_Update`, `BeltTool_Update`, `Storage_NearbyChests`) use the nearest non-vehicle body's plots, not the station's
(#5568; read in code, not run).

**What to do:** write the test you mean: the type of `p->field` for terrain (a vehicle has an `EmptyField`, not null),
`Station_Is` for stations, `vehicle && !freeFall && !contraption` for the rocket in flight.
