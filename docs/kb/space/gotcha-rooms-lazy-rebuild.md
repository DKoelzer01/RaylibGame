---
id: space.gotcha-rooms-lazy-rebuild
title: Station rooms are only re-scanned when someone asks (Station_Pressurised)
kind: gotcha
area: space
topics: [station, air, rooms, breach]
sources: [src/space/station.cpp:Station_Pressurised, src/space/stationvolumes.h:Station_CarryPressure, src/space/survival.cpp:Survival_StepFor, tests/scenarios/space_station_air.cpp]
paths: [src/space/station.cpp, src/space/stationvolumes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Trap:** nothing scans a station's rooms each step. `Station_Pressurised(body, worldPos)` compares `plot->version`
with the version of its last scan and only then calls `Station_FindRooms` and `Station_CarryPressure`.
`Station_Update` does not touch rooms.

**How it shows:**
- A wall removed and put back between two calls is never seen as a breach: the next scan finds the same room and
  carries its old air. In play `Survival_StepFor` asks every step, but only while `player.nearest` is that station.
- A station nobody stands on keeps the pressure of its last scan, whatever was built or broken since.

**What to do:** code that edits a station plot and needs the breach to count (damage, a meteor, a remote edit) calls
`Station_Pressurised` on that station after the edit, or the spec adds a per-step scan. More: `space.station-air`.
