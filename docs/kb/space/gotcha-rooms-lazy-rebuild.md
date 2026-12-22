---
id: space.gotcha-rooms-lazy-rebuild
title: Station rooms are re-scanned only when plot.version changes
kind: gotcha
area: space
topics: [station, air, rooms, breach]
sources: [src/space/station.cpp:Station_Update, src/space/station.cpp:Station_Pressurised, src/space/stationvolumes.h:Station_CarryPressure, src/space/survival.cpp:Survival_StepFor, tests/scenarios/space_station_air.cpp]
paths: [src/space/station.cpp, src/space/stationvolumes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 fact-check
status: reviewed
---
**Trap:** a station plot's rooms are rebuilt only when `plot->version` differs from the version of the last scan
(`EnsureAir` in station.cpp). The version is bumped when parts are placed or removed.

**When it runs:** `Station_Update` calls it each step for every plot of every station, and refills sealed rooms
toward 1 atm while the plot carries a StationCore. `Station_Pressurised(body, worldPos)` calls it too, so an edit
counts at once for the next question.

**How it shows:** a wall removed and put back with no step or `Station_Pressurised` call between is never a breach.

**What to do:** a change to a station plot that must alter its rooms has to move `plot->version`. More:
`space.station-air`.
