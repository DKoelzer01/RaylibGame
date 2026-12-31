---
id: progression.subsystem-beltsim-axis
title: "The belt sim is axis-generic: a vertical belt segment needs no beltsim change, only Conduit_ValidRun"
kind: subsystem
area: progression
topics: [belts, simulation, conduits]
sources: [src/engine/beltsim.cpp:Belt_MakeLine, src/engine/conduit.cpp:Conduit_Length, src/engine/beltsim.h:kBeltSub, src/space/beltmodels.cpp:DrawRun]
paths: [src/engine/beltsim.cpp, src/engine/beltsim.h, src/engine/conduit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g4
status: draft
---
**Subsystem.** The belt sim (src/engine/beltsim.cpp) is axis-generic. `Belt_MakeLine` computes `l.length = Conduit_Length(run) * kBeltSub`; `Conduit_Length` (src/engine/conduit.cpp) sums the Manhattan |dx|+|dy|+|dz| over the run's segments; `kBeltSub` (8) is the 1/64-cell units per conduit slot, a slot being 1/8 cell (src/engine/beltsim.h). `MoveItems`, `Belt_Step`, `Belt_PointAt` and `Belt_PosOf` all walk sub-steps along the run with no axis-specific branch.

**So** vertical (y) belt segments need no sim change, and none was made (#3997): `Conduit_ValidRun` accepts them - every point on a cell floor, even x and z, no diagonal or reversing segment - and the sim walks them like any axis (TEST(Conduit, BeltLift); `Conduit_CheckPlace` refuses a floating lift: only the cells at the run's lowest height need a solid cell under them, and a cell where an end docks on a port is exempt). What a vertical end cannot do is dock on a face-centre machine port (`Conduit_BeltEndAtPort` takes side faces only; progression.contract-belt-geometry), so a lift column's top delivers into a machine only through a horizontal continuation from its top; a belt end that docks on no port but lands on another run's centreline becomes `BeltEnd::Belt` in BuildBelts (src/engine/factory.cpp). The factory builds belt lines through `Belt_MakeLine` in BuildBelts (src/engine/factory.cpp). Drawing counts a vertical segment as both a segment and a lift (`stats.segments++; stats.lifts++` in `DrawRun`, src/space/beltmodels.cpp, #3997).
