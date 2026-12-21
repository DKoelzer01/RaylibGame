---
id: progression.subsystem-piston-orientation
title: Orientation on staging: Part::orient, the 24-rotation table, IsRotationPart's real list, the piston
kind: subsystem
area: progression
topics: [orientation, rotation, piston]
sources: [src/engine/plots.h:IsRotationPart, src/engine/plots.cpp:Orientation, src/engine/rotationplot.cpp:RotationPlot_Describe, "#3839", "#1269"]
paths: [src/engine/plots.h, src/engine/plots.cpp, src/engine/contraption.cpp, src/engine/rotationplot.cpp, src/engine/rotationplot.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2514bd7c delegate-p2-3893
status: draft
---
The piston (#3839) is data only on staging: `Piston`, the last PartType before Count, "extends a body with rotation
power" — no orientation behaviour for it yet; the PartPiston test in src/engine/plots.cpp pins its position, save
names and footprint. Orientation lives on the part: `Part::orient` (uint8_t, 0..23), src/engine/plots.h.

The `Part` struct (src/engine/plots.h) carries no powered or state field, so `Piston` has no powered state of its own on staging. The rotation network's real state lives in the factory's `RotationPlot` (src/engine/rotationplot.cpp) and is unreachable from src/engine/contraption.cpp, which sees only a `Plot`. A plot-local power approximation for a piston is therefore face-adjacency plus `IsRotationPart`: any face-neighbour of any footprint cell of the anchor (`Plot::Footprint`, and `Plot::partAt`, which returns -1 for an empty cell) whose type satisfies `IsRotationPart`. True rotation-network power needs factory-side plumbing; a shaft that is adjacent but not turning still counts as powered under this approximation.

`Orientation(int index)` (src/engine/plots.cpp) is one of the 24 axis-aligned rotations: a 3x3 row-major integer
matrix, index 0 the identity. `RotateOrientation(index, axis)` turns a further 90 degrees about plot axis 0/1/2.

`IsRotationPart` (src/engine/plots.h) is not one range: Shaft..Windmill, SteamEngine..SteamLab, plus explicit
Bellows, SteamAssembler, Lathe, Wiremill, TripHammer, Mixer, RotarySieve, RotaryPump, BoreholeRig (#1614, #1734,
#2071). A new rotation machine needs its own clause there.

The solver reads the matrix per part (src/engine/rotationplot.cpp): `RotationPlot_OrientFor(Int3 to)` finds the
orientation whose column 2 (M[2], M[5], M[8]) equals `to`, turning the part's local axis onto a plot axis.
`RotationPlot_Describe` maps a local offset v through v' = M*v; the local axis (+y, +x or +z) is listed in its
switch. Solver: `progression.rotation`.
