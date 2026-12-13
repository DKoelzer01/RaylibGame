---
id: space.gotcha-collidecells-normal
title: collideCells pushes along (probe - closest point), not the face normal
kind: gotcha
area: space
topics: [collision, plots]
sources: ["src/engine/plots.cpp:Plot::collideCells", "src/engine/plots.cpp:ClosestInCell", "#1731"]
paths: [src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 delegate-p2-3893
status: draft
---
**Symptom.** A spec or test expects `Plot::collideCells`'s contact normal (src/engine/plots.cpp) to be the cell's face normal and gets a different direction.

**Cause.** For a cell the normal is `normalize(p - q)`, `q = ClosestInCell(p, cell, shape)` - from the closest point of the cell's shape to the probe centre, not the face normal; a centre inside the shape pushes straight up (`{0, 1, 0}`). Exceptions: a ladder's one-way frame (#1731) uses its face normal; `edgeWallCos > 0` flattens a near-level normal to horizontal; `normalOut` is the normalised sum of the per-pass normals, in body directions. Up to 4 passes, deepest overlap first.

**What to do.** Cite src/engine/plots.cpp:Plot::collideCells; do not assume face normals.
