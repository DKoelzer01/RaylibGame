---
id: progression.subsystem-piston-orientation
title: "Orientation on staging: Part::orient, the 24-rotation table, IsRotationPart's real list, the piston"
kind: subsystem
area: progression
topics: [orientation, rotation, piston]
sources: [src/engine/plots.h:IsRotationPart, src/engine/plots.cpp:Orientation, src/engine/rotationplot.cpp:RotationPlot_Describe, "#3839", "#1269"]
paths: [src/engine/plots.h, src/engine/plots.cpp, src/engine/contraption.cpp, src/engine/rotationplot.cpp, src/engine/rotationplot.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g4
status: draft
---
The piston (#3839) is built: `src/engine/contraption.cpp` runs it (`Contraption_UpdateWorld`, called from main.cpp).
It faces its local +z turned by `Part::orient` (uint8_t, 0..23, src/engine/plots.h; `PistonFacing`).

The `Part` struct (src/engine/plots.h) carries no powered or state field; a drive's state and progress are in its
`Contraption` record. `PistonPowered` is true when any face-neighbour of any footprint cell of the anchor
(`Plot::Footprint`, `Plot::partAt`, which returns -1 for an empty cell) satisfies `IsRotationPart`. It does not look at
speed: a shaft that is adjacent but not turning still powers it. `Factory::RotationAt` reports a rotation part's rpm on
plots near the player.

`Orientation(int index)` (src/engine/plots.cpp) is one of the 24 axis-aligned rotations: a 3x3 row-major integer
matrix, index 0 the identity. `RotateOrientation(index, axis)` turns a further 90 degrees about plot axis 0/1/2.

`IsRotationPart` (src/engine/plots.h) is not one range: Shaft..Windmill, SteamEngine..SteamLab, plus explicit
Bellows, SteamAssembler, Lathe, Wiremill, TripHammer, Mixer, RotarySieve, RotaryPump, BoreholeRig (#1614, #1734,
#2071). A new rotation machine needs its own clause there.

`RotationPlot_OrientFor(Int3 to)` (src/engine/rotationplot.cpp) returns the orientation whose column 2 (M[2], M[5], M[8])
equals `to`. `RotationPlot_Describe` reads the matrix per part and maps a local offset v through v' = M*v; the local axis (+y, +x or +z) is chosen there by part
type. Solver: `progression.rotation`.
