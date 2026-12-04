---
id: water.gotcha-cell-key-overflow
title: Key() is for bricks only: cell coordinates overflow its 11-bit fields
kind: gotcha
area: water
topics: [fluids, data-layout, levelling]
sources: [src/engine/fluid.cpp:Key, src/engine/fluid.cpp:CellKey, src/engine/waterfield.h:WaterField::BrickKey, "#1855"]
paths: [src/engine/fluid.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Symptom (#1855 M9): far from a site's origin, unrelated cells merged in the levelling pass.

Cause: `Key(i, j, k)` in fluid.cpp (and `WaterField::BrickKey`) packs three coordinates into 11 bits each, offset by
1024: fine for bricks (+-1024). A site reaches 256 m = +-1024 cells of 0.25 m, and a little past that at its edge, so
cell coordinates spilled into the next field: `Key(0, 0, 1030) == Key(0, 1, -1018)`.

Fix in place: `CellKey(i, j, k)` (21 bits a coordinate) for anything keyed by cell. Unit test
`Fluid.CellKeysStayApartPastTheBrickKeysRange`.

What to do: key bricks with `Key` / `BrickKey`, cells with `CellKey`. This is one case of a wider pattern: constants and
ranges chosen for 1 m cells were not all rescaled when cells became 0.25 m (#714).
