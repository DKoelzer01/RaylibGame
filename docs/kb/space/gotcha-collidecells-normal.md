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
verified: 2026-12-13 2b63374d Space cards p2-3893-batch6
status: draft
---
**Symptom.** A spec or test expects `Plot::collideCells`'s contact normal (src/engine/plots.cpp) to be the cell's face normal and gets a different direction.

**Cause.** For a cell the normal is `normalize(p - q)`, `q = ClosestInCell(p, cell, shape)` - from the closest point of the cell's shape to the probe centre, not the face normal; a centre inside the shape pushes straight up (`{0, 1, 0}`). Exceptions: a ladder's one-way frame (#1731) uses its face normal; `edgeWallCos > 0` flattens a near-level normal to horizontal; `normalOut` is the normalised sum of the per-pass normals, in body directions. Up to 4 passes, deepest overlap first. ClosestInCell is not an exact closest point: it clamps to the unit cell box and runs exactly 3 fixed projection iterations over the shape's planes with no convergence check, so at a box-clipped plane edge the point can still overshoot a plane when the loop ends and is returned as is; a unioned shape (#3727) takes the nearer of its two wedges' points, each from the same 3-iteration structure. The per-pass push depth (rc - len) is measured against that approximate point, so a test that pins a post-collision position must allow for the approximation instead of assuming one exact push.

**What to do.** Cite src/engine/plots.cpp:Plot::collideCells; do not assume face normals.
