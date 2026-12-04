---
id: space.gotcha-vehicle-flag
title: Planetoid::vehicle is true for stations too
kind: gotcha
area: space
topics: [planetoid, station, rocket, frames]
sources: [src/engine/world.cpp:Planetoid::Planetoid, src/engine/frames.cpp, src/engine/player.cpp, src/space/station.cpp:Station_Is, src/engine/worldtypes.h:Planetoid]
paths: [src/engine/worldtypes.h, src/engine/world.cpp, src/engine/frames.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Trap:** the `Planetoid` constructor that takes an `EmptyField` sets `vehicle = true`, `surfaceGravity = 0` and
`gravityRadius = 1`. Both a flying rocket and a station are built with it, so `vehicle` means "a body made of parts,
with no terrain", not "a rocket".

**How to tell them apart:** a station also has `freeFall = true`; `Station_Is(body)` asks the station list. frames.cpp
and player.cpp skip only `vehicle && !freeFall` ("a flying rocket isn't a frame; a station is").

**How a mistake shows:** a loop with `if (p->vehicle) continue;` also skips stations. That is right for terrain,
audio, streaming and the ordinary body save (stations are saved by `Station_Save`), and wrong for anything a player
can stand on, such as frames, gravity carry or `player.nearest` choice.

**What to do:** write the test you mean: `p->field` kind for terrain, `Station_Is` for stations, `vehicle &&
!freeFall` for the rocket in flight.
