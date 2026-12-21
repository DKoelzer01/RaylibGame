---
id: terrain.gotcha-river-diagnostic-lake-asymmetries
title: nearest() and forEachPieceNearId disagree on inLake pieces; fineLakeAt has a coarse cutoff
kind: gotcha
area: terrain
topics: [rivers, lakes, queries]
sources: [src/engine/rivers.cpp, src/engine/rivers.h, "#3893"]
paths: [src/engine/rivers.cpp, src/engine/rivers.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-terrain-cards-3893zzk
status: draft
---

The two point queries walk the same per-cell piece list (`index[cellOf(dir)]`) and filter differently. `nearest()` has no `inLake` skip: a piece lying in a lake competes like any other, and its hit is filled from the piece's own `la`/`lb` (stepping across the fall), not `valleyLevel`. Its distance and level comparisons are strict `<`, so a tie keeps the piece already held. `forEachPieceNearId` skips pieces marked `inLake` (and ones outside `reach`) and reports `valleyLevel` for the rest.

`fineLakeAt` applies a coarse cutoff before any scan: `lakeSteps[cell]` counts index-grid steps (breadth first from the lake cells, capped at 255) to the nearest lake cell, and a non-lake cell whose `lakeSteps` exceeds 1 returns false (comment: "no lake cell within ~200 m"). Its scan covers the flow neighbours of the queried cell and the flow neighbours of those neighbours — two rings, "the nearest lake cell within two cells" — and for each lake cell found computes `d = max(0, distance between the two directions * R - 0.5 * cellSize)`, reporting it as `outside` only when `d < 2 * kLakeMargin` (candidates at that distance or beyond are skipped).
