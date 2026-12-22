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
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`Plot::Footprint(const Part&, std::vector<std::pair<Int3,CellShape>>& out)` is a public static member that expands a part to its occupied cells with
the orientation applied (cells rotated about the origin cell centre). The per-type cell table is private to plots.cpp, so any code elsewhere that needs
the cells of a part (support or float checks, flood fills, hand-placed structures) must call it.

**Footprints by type (`PartCells` in `plots.cpp`; read them with `Plot::Footprint`, 2026-12-12).** Gate, Hatch, Airlock, Fence: 2x2 cells {0,y,z}, a 10 cm non-full board across the x-plane, so a doorway needs a 2x2 hole and one door part covers 4 cells. Bed: 2x1x4 full. Anvil and Bellows: 1 cell, full. Kiln, Bloomery, ForgeHammer, Cauldron, ResearchTable, Chest and most machines: 2x2x2 full. Campfire: 2x1x2, NON-full (0.25 m ash bed). Farmland: 2x1x2 full; Shrine: 2x3x2 full. **Cube** is exactly one full cell; **Slope** is one cell at the same key with a non-full shape (one plane, n = {0,1,1}, d = 1), so retype keeps the key and changes the shape. A consumer that recomputes a cell's solidity from its shape tests full-ness first (a full shape is in), then every plane (a non-full shape is in only if `dot(n[k], {0.5,0.5,0.5}) <= d[k]` holds for all k < planes) (the proposal wrote this as one boolean; read plots.cpp before relying on the exact form). Used by #3775 settlement rooms and the #3652 change log.

RocketEngine, FuelTank, Cockpit, Cabin, StationCore: 2x2x2 full. A test placing one needs 2 free cells on each axis from
the origin (in a hollow 3x3x3 shell, origin (1,1,1) hits the wall).
