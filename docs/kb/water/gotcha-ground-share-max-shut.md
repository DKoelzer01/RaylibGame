---
id: water.gotcha-ground-share-max-shut
title: The game caps a ground share at 240 (kMaxShut) - a test fixture must handle higher shares itself
kind: gotcha
area: water
topics: [fluids, tests, cells]
sources: ["src/engine/fluid.cpp:kMaxShut", "src/engine/fluid.cpp:Classify", "src/engine/fluidkernel.cpp:SlopedSheet", "#2762"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893
status: draft
---
A fluid cell's capacity is `CAP = 255 - SH` (ground share SH in bits 24-31). `Classify` clamps a share to `kMaxShut` = 240,
so a classified cell keeps at least 15 fill units of room.

A hand-built grid has no clamp. The sloped-bed fixture `SlopedSheet` (kernel unit tests) snaps a share above 240: the bed
cell becomes a full solid row and the water goes in the cell above (SH = 0, CAP = 255). At or under 240, water that does
not fit the bed cell's room is split into the cell above.

A snapped water cell's run has bed 0 relative to its row, which can change the pair geometry there (a spill over an empty
neighbour cell instead of a same-row wet pair).
