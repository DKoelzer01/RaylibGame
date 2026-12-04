---
id: space.gotcha-stationair-unwired
title: StationAir (stationair.h) is tested but the game does not use it
kind: gotcha
area: space
topics: [station, air, model, dead-code]
sources: [src/space/stationair.h:StationAir, src/space/station.cpp:Station_Pressurised, src/space/stationvolumes.h:Station_CarryPressure, "#1275"]
paths: [src/space/stationair.h, src/space/station.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Trap:** `src/space/stationair.h` has a full air model: `StationAir` with modules, doors and breaches, `step(dt)`,
`pressureOf(id)`, and a leak speed `kLeak = 40 m/s` (GUESS). It has five unit tests (`StationAir.*` in station.cpp).
Its only users are those tests.

**What the game uses:** rooms from `Station_FindRooms` plus `Station_CarryPressure`. There a breach empties the room
in the same update; nothing leaks over time, and doors do not share pressure gradually (`space.station-air`).

**How a mistake shows:** a spec that "tunes the leak rate" by changing `kLeak` passes its unit tests and changes
nothing in play.

**What to do:** gradual leaks, breaches and modules are open work in #1275 (Plan 13 step 3: stations v2). Wiring
`StationAir` to rooms is a design step for the Space session, not a small chunk.
