---
id: water.gotcha-cell-key-overflow
title: "Do not key site cell coordinates with Key(): they overflow its 11-bit fields"
kind: gotcha
area: water
topics: [fluids, data-layout, levelling]
sources: [src/engine/fluid.cpp:Key, src/engine/fluid.cpp:CellKey, src/engine/waterfield.h:WaterField::BrickKey, "#1855"]
paths: [src/engine/fluid.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck
status: reviewed
---
Symptom (#1855 M9): far from a site's origin, unrelated cells merged in the levelling pass.

Cause: `Key(i, j, k)` in fluid.cpp (and `WaterField::BrickKey`) packs three coordinates into 11 bits each, offset by
1024: fine for bricks (+-1024). A site reaches 256 m = +-1024 cells of 0.25 m, and a little past that at its edge, so
cell coordinates spilled into the next field: `Key(0, 0, 1030) == Key(0, 1, -1018)`.

Fix in place: `CellKey(i, j, k)` (21 bits a coordinate) for keys of site cell coordinates. Unit test
`Fluid.CellKeysStayApartPastTheBrickKeysRange`.

What to do: key bricks with `Key` / `BrickKey`, site cells with `CellKey`. `Key` also serves small relative cell offsets
(`WalkOutlet`), which stay within its range. This is one case of a wider pattern: constants and
ranges chosen for 1 m cells were not all rescaled when cells became 0.25 m (#714).
