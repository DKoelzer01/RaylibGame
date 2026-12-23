---
id: progression.gotcha-belt-port-odd-slot
title: Belt points are even slots, east and south ports are odd
kind: gotcha
area: progression
topics: [belts, conduits, ports]
sources: [src/engine/conduit.cpp:Conduit_BeltEndAtPort, src/space/belttool.h, "#2051", "#2559"]
paths: [src/engine/conduit.cpp, src/space/belttool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: reviewed
---
**Symptom.** #2051 (belts can't connect to E or S face item ports): ends snapped to west and north ports only.

**Cause.** Belt points sit on even conduit slots (1/8 cell; `src/space/belttool.h`). A port on a +x or +z face is at
slot `cell * 8 + 7`, which is odd; the first rule wanted the belt end exactly on the port slot.

**Rule on staging** (`Conduit_BeltEndAtPort`): a side face only, the run's end segment along the face's normal axis, the end on the cell's floor layer, in the port's cell, at most 1 slot
from the port along the belt's axis (slot 6 for E and S), and 2..6 slots across the face (#2559 (conduit mini-ports):
anywhere the belt's width fits). Unit test `Conduit.BeltPorts`.

**What to do.** When a rule compares sub-grid coordinates of two things on different grids (belts even, ports 0 and
7), test all four faces.
