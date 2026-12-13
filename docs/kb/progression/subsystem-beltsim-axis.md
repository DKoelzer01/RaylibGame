---
id: progression.subsystem-beltsim-axis
title: The belt sim is axis-generic: a vertical belt segment needs no beltsim change, only Conduit_ValidRun
kind: subsystem
area: progression
topics: [belts, simulation, conduits]
sources: [src/engine/beltsim.cpp:Belt_MakeLine, src/engine/conduit.cpp:Conduit_Length, src/engine/beltsim.h:kBeltSub]
paths: [src/engine/beltsim.cpp, src/engine/beltsim.h, src/engine/conduit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 p2-3893-batch2
status: draft
---
**Subsystem.** The belt sim (src/engine/beltsim.cpp) is axis-generic. `Belt_MakeLine` (:11) computes `l.length = Conduit_Length(run) * kBeltSub` (:14); `Conduit_Length` (src/engine/conduit.cpp:190-198) sums the Manhattan |dx|+|dy|+|dz| over the run's segments; `kBeltSub = 8` sub-steps per block (src/engine/beltsim.h:23). `MoveItems` (:73), `Belt_Step` (:102), `Belt_PointAt` (:151) and `Belt_PosOf` (:169) all walk sub-steps along the run with no axis-specific branch.

**So** a vertical (y) belt segment would need no sim change: nothing in beltsim.cpp assumes x/z movement. What forbids vertical belts today is the placement rule in `Conduit_ValidRun` ("a belt is horizontal", conduit.cpp:156-178), not the sim. The factory builds belt lines through `Belt_MakeLine` in BuildBelts (src/engine/factory.cpp:1127). To allow y belts, change `Conduit_ValidRun` only; beltsim follows automatically.
