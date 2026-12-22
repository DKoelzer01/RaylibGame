---
id: space.gotcha-stationair-unwired
title: StationAir (stationair.h) is tested but the game does not use it
kind: gotcha
area: space
topics: [station, air, model, dead-code]
sources: [src/space/stationair.h:StationAir, src/space/station.cpp:Station_Pressurised, src/space/stationvolumes.h:Station_CarryPressure, src/space/stationvolumes.h:Station_StepRoomAir, "#1275"]
paths: [src/space/stationair.h, src/space/station.cpp, src/space/stationvolumes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b fact-check
status: reviewed
---
**Trap:** `src/space/stationair.h` has a full air model: `StationAir` with modules, doors and breaches, `step(dt)`,
`pressureOf(id)`, and a leak speed `kLeak = 40 m/s` (GUESS). It has five unit tests (`StationAir.*` in station.cpp).
Its only users are those tests.

**What the game uses:** rooms from `Station_FindRooms` plus `Station_CarryPressure`. There a breached room is vented
when the rooms are next rebuilt, not leaked over time, and doors do not share pressure gradually. Sealed rooms on a plot
with a `StationCore` refill at 0.05 atm/s (GUESS, `Station_StepRoomAir`).

**How a mistake shows:** a spec that "tunes the leak rate" by changing `kLeak` can pass its unit tests and changes
nothing in play.

**What to do:** gradual leaks and the rest of stations v2 are open work in #1275 (Plan 13 step 3: stations v2). Wiring
`StationAir` to rooms is a design step for the Space session, not a small chunk.
