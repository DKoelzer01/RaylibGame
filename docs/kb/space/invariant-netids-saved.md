---
id: space.invariant-netids-saved
title: Rocket and station netIds are allocated once and saved
kind: invariant
area: space
topics: [netid, saves, rocket, station]
sources: [src/space/rocket.cpp:Launch, src/space/station.cpp:Station_Create, src/engine/netid.h:NetId_Allocate, src/space/gamesave.cpp:GameSave_Register, "#317"]
paths: [src/space/rocket.cpp, src/space/station.cpp, src/engine/netid.h, src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 fact-check
status: reviewed
---
`enum class NetKind { None, Body, RingRock, Animal, Vehicle, Station, Player, Settler }`. Bodies and ring rocks get ids that
can be computed again (creation index; name hash + rock index). A flying rocket (`NetKind::Vehicle`) and a station
(`NetKind::Station`) get theirs from `NetId_Allocate`, a per-world counter that never reuses a number.

So the id is written to the save: `rocket_id <netId>` after the rocket's lines, `station_id <netId>` after each
station's. On load the body first gets a fresh id, and the `_id` line replaces it. `NetId_Save` is the first extras
line, so the counter is restored before anything allocates.

If broken (id not saved, or allocated again on load): frame lines (`rocket_frame <netId> ...`, `player_frame`) and
`player.nearest` records point at no body after a load; with frames on, the player or rocket is restored in the wrong
frame.
