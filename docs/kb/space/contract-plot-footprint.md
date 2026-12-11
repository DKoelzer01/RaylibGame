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
