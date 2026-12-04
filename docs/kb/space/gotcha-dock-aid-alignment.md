---
id: space.gotcha-dock-aid-alignment
title: The HUD's dock aid passes zero axes: alignmentDeg is meaningless there
kind: gotcha
area: space
topics: [station, docking, hud]
sources: [src/space/rocket.cpp:Rocket_DrawHUD, src/space/dockaid.h:ComputeDockAid, src/space/dockaid.h:DockWithinTolerance, src/space/rocket.cpp:Rocket_Dock]
paths: [src/space/rocket.cpp, src/space/dockaid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Trap:** `ComputeDockAid(relPos, relVel, ourAxis, targetAxis)` returns `DockAid { range, closingSpeed, lateralSpeed,
closestApproach, timeToClosest, alignmentDeg }`. `Rocket_DrawHUD` calls it with both axes `DVec3(0, 0, 0)`, because
stations have no ports yet. With zero axes `alignmentDeg` comes out as 90 degrees, always.

**What docking really checks:** `Rocket_Dock` and the HUD's green state use only range <= `kDockRange` (40 m) and
relative speed <= `kDockSpeed` (2 m/s). `DockWithinTolerance(aid, maxRange, maxClosing, maxLateral, maxAlignDeg)`
exists and is unit-tested (`DockAid.Tolerance`); its only callers are those tests in
station.cpp.

**What to do:** do not show or gate on `alignmentDeg` until dock ports give real axes (dock modules, #1275). The
range in the aid is to the station's nearest part, not to its centre.
