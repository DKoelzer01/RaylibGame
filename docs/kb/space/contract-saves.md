---
id: space.contract-saves
title: Rockets, stations and ring rocks in the save file
kind: contract
area: space
areas: [space, core]
topics: [saves, rocket, station, ring, frames]
sources: [src/space/rocket.cpp:Rocket_Save, src/space/rocket.cpp:Rocket_LoadLine, src/space/station.cpp:Station_Save, src/space/station.cpp:Station_LoadLine, src/engine/ring.cpp, src/space/gamesave.cpp:GameSave_Register, src/engine/saveversion.h:kSaveVersion, "#317", "#2074", "#1693"]
paths: [src/space/rocket.cpp, src/space/station.cpp, src/engine/ring.cpp, src/space/gamesave.cpp, src/engine/saveversion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g2
status: reviewed
---
`kSaveVersion` is 17. The rocket and station lines live in the world file's extras block, written by the hook in
`GameSave_Register` in this order: `NetId_Save` first, ... `Rocket_Save(f)`, ... `Station_Save(f)`. Load: `Station_Reset()`
before the lines, then `Rocket_LoadLine(tok, f)` and `Station_LoadLine(tok, f)` take the tokens they know.

**Rocket.** `rocket none`, or `rocket flying` + 19 numbers: com (3, `%.6f`), vel (3), rotation quaternion (4),
angular velocity (3), comLocal (3), throttle, fuel, flightTime. Then its plots (`PlotSet::save`), its machines
(`Factory::Save`), `rocket_id <netId>`, and with frames on `rocket_frame <netId> F|C <pos xyz> <vel xyz>` (`%.9f`;
read only when frames are on and the rocket is flying). It is written only while the rocket's frame state is valid. A rocket on a pad is not in these lines: it is an
ordinary plot of its body, and loading the `rocket` line calls `Rocket_Reset`, so a player boarded on the pad is on
foot after a load.

**Station.** `station <parentName> <r xyz> <v xyz> <rot xyz> <radius>`, its plots and machines, `station_id <netId>`, `station_reserve <m3>`.
Elements are rebuilt from r and v; the parent is found by name.

**Ring rocks** (outside the extras block, written by `RingSystem::save` after the bodies). `ringrock <ringNo> <rock> strokes <N>` with plots and machines; the body save skips `vehicle` bodies
and promoted rocks. A `ringNo` with no ring is skipped on load.

**Space promises:** ids are saved (`space.invariant-netids-saved`); a body's name in bodies.txt is not changed once stations can orbit it.

**Not saved:** room air (rooms load at 1 atm if the station has a reserve, else empty), warp level, autopilot mode, the rocket's leading-face temperature.

**The save side promises:** an unknown token is dropped, word by word (`space.gotcha-save-unknown-tokens`); parts
are saved by name through the `part_palette` line (version 14, #1881); saves from version 13 to 16 are migrated
(src/engine/savemigrate.cpp), older ones are refused (`kOldestSaveVersion` = 13, #1693).

Changing a line's format is save-breaking: note it in the PR. Frames in the player
record: `water.contract-saves`.
