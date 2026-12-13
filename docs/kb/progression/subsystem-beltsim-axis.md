---
id: progression.subsystem-beltsim-axis
title: The belt sim is axis-generic: a vertical belt segment needs no beltsim change, only Conduit_ValidRun
kind: subsystem
area: progression
topics: [belts, simulation, conduits]
sources: [src/engine/beltsim.cpp:Belt_MakeLine, src/engine/conduit.cpp:Conduit_Length, src/engine/beltsim.h:kBeltSub, src/space/beltmodels.cpp:DrawRun]
paths: [src/engine/beltsim.cpp, src/engine/beltsim.h, src/engine/conduit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 p2-3893-batch2
status: draft
---
**Subsystem.** The belt sim (src/engine/beltsim.cpp) is axis-generic. `Belt_MakeLine` (:11) computes `l.length = Conduit_Length(run) * kBeltSub` (:14); `Conduit_Length` (src/engine/conduit.cpp:190-198) sums the Manhattan |dx|+|dy|+|dz| over the run's segments; `kBeltSub = 8` sub-steps per block (src/engine/beltsim.h:23). `MoveItems` (:73), `Belt_Step` (:102), `Belt_PointAt` (:151) and `Belt_PosOf` (:169) all walk sub-steps along the run with no axis-specific branch.

**So** vertical (y) belt segments need no sim change, and none was made (#3997): `Conduit_ValidRun` accepts them - every point on a cell floor, even x and z, no diagonal or reversing segment - and the sim walks them like any axis (TEST(Conduit, BeltLift); `Conduit_CheckPlace` refuses a floating lift: only the run's lowest cell needs a solid cell under it). What a vertical segment cannot do is dock: a belt end must sit on a cell floor within one slot of a face-centre port slot (progression.contract-belt-geometry), so a lift column's top delivers only through a horizontal continuation. The factory builds belt lines through `Belt_MakeLine` in BuildBelts (src/engine/factory.cpp). Drawing counts a vertical segment as both a segment and a lift (`stats.segments++; stats.lifts++` in `DrawRun`, src/space/beltmodels.cpp, #3997).
