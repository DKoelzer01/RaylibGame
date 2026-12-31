---
id: space.gotcha-dock-aid-alignment
title: "The HUD's dock aid passes zero axes: alignmentDeg is meaningless there"
kind: gotcha
area: space
topics: [station, docking, hud]
sources: [src/space/rocket.cpp:Rocket_DrawHUD, src/space/dockaid.h:ComputeDockAid, src/space/dockaid.h:DockWithinTolerance, src/space/rocket.cpp:Rocket_Dock]
paths: [src/space/rocket.cpp, src/space/dockaid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: reviewed
---
**Trap:** `ComputeDockAid(relPos, relVel, ourAxis, targetAxis)` returns `DockAid { range, closingSpeed, lateralSpeed,
closestApproach, timeToClosest, alignmentDeg }`. `Rocket_DrawHUD` calls it with both axes `DVec3(0, 0, 0)`. With zero axes `alignmentDeg` comes out as 90 degrees, always.

**What docking really checks:** `Rocket_Dock` and the HUD's green state use range <= `kDockRange` (40 m), relative
speed <= `kDockSpeed` (2 m/s) and the port check (`Station_DockPort` must not answer `Refused`: a station with docking
ports wants the ship in front of an open one). `DockWithinTolerance(aid, maxRange, maxClosing, maxLateral, maxAlignDeg)`
exists and is unit-tested (`DockAid.Tolerance`); its only callers are those tests in
station.cpp.

**What to do:** do not show or gate on the HUD's `alignmentDeg` while it passes no port axes. The
range in the aid is to the station's nearest part, not to its centre.
