---
id: water.sites-bricks-cells
title: "Sites, bricks and cells: the simulation's data layout and units"
kind: subsystem
area: water
topics: [fluids, data-layout]
sources: [src/engine/fluid.cpp:Site, src/engine/fluid.cpp:Brick, src/engine/fluid.cpp:SiteFor, src/engine/fluid.cpp:MaxBricks, src/engine/waterfield.h:WaterField::Brick, src/engine/waterfield.cpp:WaterField::CellSize, src/engine/fluidkernel.h:FluidKernel::Params, "#454", "#642"]
paths: [src/engine/fluid.cpp, src/engine/waterfield.h, src/engine/waterfield.cpp, src/engine/fluidkernel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w3
status: reviewed
---
**Site.** A grid in a tangent frame (unit axes `e`, `n`, `u` = east, north, up; `origin` body-local) anchored at the
first disturbance. It reaches `kSiteReach` = 256 m from its origin; a disturbance within `kSiteJoin` = 180 m joins it.
"Down" in a site is `-u` (the planet's curve over a site is ignored). A site belongs to one body (`Site::body`, the
body's runtime `id`).

**Brick.** 16 x 16 x 16 cells (`B` = 16 in fluid.cpp, `WaterField::kBrick`), allocated where water goes
(`Site::ensure`), at most `MaxBricks()` a site (32768 at 0.25 m cells). Brick key: `Key(bi, bj, bk)`, 11 bits a
coordinate (+-1024 bricks). Index in a brick: `x + 16 y + 256 z` (`Idx`). Neighbours: `nbr[6]` = -x +x -y +y -z +z.

**Cell.** Edge `WaterField::CellSize()` = 0.25 m by default (`water.switch-fluid-cell`). Per cell, one byte each:
- `fill` 0-255: 255 = a whole cell = `WaterField::CellVolume()` = 0.015625 m^3. So 1 m^3 = 16320 units.
- `flags`: `kSolid` 1, `kSource` 2 (infinite generated water, held at its level), `kStatic` 4 (inside infinite generated
  water), `kDug` 8 (open only because of an edit: infinite water may flow in), `kSink` 16 (downstream end of a released
  river reach); bits 5-7 = the fluid kind (`CellKind`).
- `target`: the level a source cell is held at.
- `shut` 0-240: the share of an open cell that is ground, taken as lying at its bottom (#454). The cell holds
  `255 - shut` (`Cap`); its water stands at `shut + fill` (`Height`). Measured in `Classify`; not saved.

**Kernel layout.** One uint32 a cell: fill | flags << 8 | target << 16 | shut << 24, at `slot * 4096 + index`. `Params`
carries `units` (fill units per m^3) and `hu` (per metre of height), set by `Params::setCell`. `BrickRecords` (fluid.cpp)
feeds `Brick::rec` through `FluidKernel::ColumnRecord` (the fluid census in fluid.cpp calls it too, on its own copy): per brick it builds the 256 column records with the word
fill | flags << 8 | shut << 24 (no target byte, unlike the `CpuTick` pack), above/below words from the ready neighbour
faces or `FluidKernel::kNoCell`, the film floor from `WaterField::FilmMinFill()`, and counts the simple (`kColSimple`)
and wet records. `Brick::rec` is rebuilt in the publish pass only when the brick or the brick over or under it has `recDirty` set (`BrickRecords` is called from there, not from every publish); its consumers are
`TileAfterRecords`, the tile upload, the hand-over mask (`handOverMask`) and the `TilesCheck` test compare. Host code needing current column data should copy the pattern into a local
array.

**Published copy.** `WaterField::Brick` holds `fill`, `flags`, `shut`, plus `drawn` (the fill eased toward the true fill,
read only by the mesher), `kinds` (bit per kind present), `moving`, `flow` (per column, cm/s) and `hand` (bit per column the height surface draws).

A cell's fill is one byte. True compression (over-full cells) waits for a 16-bit fill (#642).

Do not: convert cells to metres with a literal 1 or 0.25 (use `CellSize()`); key a single cell with `Key` (use
`CellKey`, see `water.gotcha-cell-key-overflow`); assume `fill == 255` means full when `shut > 0`.
