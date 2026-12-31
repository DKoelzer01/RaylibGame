---
id: water.gotcha-fill-unit-constants
title: Constants written in fill units or cells were tuned for 1 m cells and not all rescaled to 0.25 m
kind: gotcha
area: water
topics: [fluids, cell-size, rendering, mesher]
sources: [src/engine/waterfield.cpp:kShallow, src/engine/waterfield.cpp:kFilmLift, src/engine/voxel.cpp:kSkin, src/engine/fluid.cpp:Key, "#714", "#1855", "#2759", "#2760", "Z:/claude-media/notes/water/2026-11-30-fluid-review.md"]
paths: [src/engine/waterfield.cpp, src/engine/voxel.cpp, src/engine/fluid.cpp, src/engine/world.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: reviewed
---
Symptom: at the 0.25 m default (#714) a length counted in cells or fill units is four times smaller than at 1 m cells
(an area 16 times, a volume 64 times): shallow water drawn as a grid of caps, films that pop, keys that collide.

Cause: a fill unit is 1/255 of a **cell**, so a constant in units changes its size in metres with the cell. Known
cases:
- `kShallow` = 64 units: 25 cm at 1 m cells, 6.3 cm at 0.25 m; the sheet tolerance (8 units), the publish threshold
  (6 units) and `kShowMag` likewise (`water.water-mesh`). Not rescaled.
- `Key` with 11 bits a coordinate was sized for bricks and 1 m cells (`water.gotcha-cell-key-overflow`, fixed).
- Already scaled (the model to follow): `kFilmLift`, `kSettleDiff`, `MaxBricks`, `Params::setCell`.

What to do:
- A new threshold is written in metres or m^3 and converted with `WaterField::CellSize()` / `CellVolume()`.
- Do not rescale the existing drawing constants blind: each needs a before and after capture (the owner's answer,
  2026-12-04: rescaling is wanted, as part of #2759 / #2760 / #643, one constant at a time; unverified, not in
  decisions.md).
- A test that passes at 0.25 m says nothing about `RAYLIBGAME_FLUID_CELL=1`; say which size a number was measured at.
