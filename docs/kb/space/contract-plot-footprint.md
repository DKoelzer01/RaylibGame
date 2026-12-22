---
id: space.contract-plot-footprint
title: Plot::Footprint is the only public way to get a Part's cells
kind: contract
area: space
topics: [plots, parts]
sources: ["src/engine/plots.h:Plot::Footprint", "src/engine/plots.cpp:Plot::Footprint", "#3172"]
paths: [src/engine/plots.h, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`Plot::Footprint(const Part&, std::vector<std::pair<Int3,CellShape>>& out)` is a public static member that expands a part to its occupied cells with
the orientation applied (cells rotated about the origin cell centre). The per-type cell table is private to plots.cpp, so any code elsewhere that needs
the cells of a part (support or float checks, flood fills, hand-placed structures) must call it.

**Footprints by type (`PartCells` in `plots.cpp`, unrotated).** Gate, Hatch, Airlock, Fence: cells {0,y,z}, y and z 0..1, a non-full board 0.2 of a cell thick across the x-plane, so a doorway needs a 2x2 hole and one door part covers 4 cells. Bed: 2x1x4 full. Anvil and Bellows: 1 cell, full. Kiln, Bloomery, ForgeHammer, Cauldron, ResearchTable, Chest and most machines: 2x2x2 full. Campfire: 2x1x2, NON-full (ash bed 0.25 of a cell high). Farmland: 2x1x2 full; Shrine: 2x3x2 full. Cube: one full cell. Slope: one non-full cell, n = {0,1,1}, d = 1.

**Solidity of a cell shape** (`CellShape`, plots.h): `full` means the whole cell; else a point is solid if `dot(n[k], p) <= d[k]` for every plane k, or for either plane when `unioned` (ValleyRoof).

RocketEngine, FuelTank, Cockpit, Cabin, StationCore: 2x2x2 full. A test placing one needs 2 free cells on each axis from
the origin (in a hollow 3x3x3 shell, origin (1,1,1) hits the wall).
