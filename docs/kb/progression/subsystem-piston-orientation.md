---
id: progression.subsystem-piston-orientation
title: Pistons and rotation on staging: Piston is data-only, rotation power is approximated locally, Orientation is a row-major 3x3 table
kind: subsystem
area: progression
topics: [piston, rotation, contraption, orientation]
sources: [src/engine/plots.h:IsRotationPart, src/engine/plots.h:Orientation, src/space/contraption.cpp, "#508", "#509"]
paths: [src/engine/plots.h, src/space/contraption.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**What exists today.** `PartType::Piston` is data-only on staging: no powered field, and `RotationPlot` state is unreachable from `src/space/contraption.cpp`. `IsRotationPart` (`src/engine/plots.h`) covers `Shaft` through `Windmill`, `Shaft` included. `Plot::Footprint` and `Plot::partAt` are public (`partAt` returns -1 for an empty cell), so a plot-local power approximation is: for each face-neighbour of the anchor footprint cells, count parts with `IsRotationPart`. True rotation power (torque between plots) needs factory plumbing that does not exist yet.

**Orientation tables.** `Orientation(int)` (`src/engine/plots.h`) is a row-major `int[9]`; index 0 is the identity and `RotateOrientation` composes them. Vectors follow the column-vector convention `v' = M * v`, so the local +z axis is column 2: `M[2]`, `M[5]`, `M[8]`. A part's facing is its local axis transformed by the table; identity means unrotated.
