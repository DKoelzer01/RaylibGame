---
id: water.gotcha-ground-share-max-shut
title: A ground share over 240 (kMaxShut) leaves under 15 fill units - snap thin water a row up
kind: gotcha
area: water
topics: [fluids, tests, cells]
sources: ["src/engine/fluid.cpp:kMaxShut", "#2762"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
A fluid cell's capacity is `CAP = 255 - SH` (ground share SH in bits 24-31). `kMaxShut` is 240 (src/engine/fluid.cpp): a bed
cell whose ground share is above 240 has under 15 fill units of room, so a thin sheet (say 18 units) cannot sit in it.
A test fixture that builds a sloped bed with a per-column ground share must snap: when the share exceeds 240, make the
bed cell a full solid row and put the water in the cell above (SH = 0, CAP = 255). Note that the snapped water cell's
column run then has bed 0 relative to its row, which changes the pair geometry there (a spill pair, not a same-row pair).
