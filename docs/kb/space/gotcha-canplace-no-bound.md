---
id: space.gotcha-canplace-no-bound
title: Plot::canPlace checks cell occupancy only - place() grows the plot box
kind: gotcha
area: space
topics: [plots, benches]
sources: ["src/engine/plots.h:Plot::canPlace", "src/engine/plots.h:Plot::growBox", "src/engine/plots.cpp:Plot::place"]
paths: [src/engine/plots.h, src/engine/plots.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`Plot::canPlace` (src/engine/plots.h) tests that the part's cells are free; it does not test that the part lies inside the
plot's current box. `Plot::place` returns the placed index and calls `growBox` to cover the new cells. So a synthetic or
bench site can place a grid wider than the plot's first box with no bound failure, and it exercises the same path real
sites use (a site job placing parts). Cells are 0.5 m (`kCellSize`); a 2x2-cell part such as `PartType::Block` on a 2-cell stride
has disjoint footprints. Checked from the proposal's reading of the code; the `place`/`growBox` link is unverified here.
