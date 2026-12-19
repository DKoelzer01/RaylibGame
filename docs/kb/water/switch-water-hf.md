---
id: water.switch-water-hf
title: RAYLIBGAME_WATER_HF, GPU water surface phase 1 (column records and tiles, nothing drawn)
kind: switch
area: water
topics: [gpu, water-mesh, switches]
sources: ["src/engine/fluidkernel.cpp:ColumnRecord", "resources/compute/fluid_flowpack.comp:columnRecord", "src/engine/waterhf.cpp", "#3450", "#3449", "PR #3501"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluid.cpp, src/engine/waterhf.cpp, resources/compute/fluid_flowpack.comp]
confidence: doc-derived
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
Phase 1 of 6 of the GPU water surface (design #3449). `RAYLIBGAME_WATER_HF=1` (EnvFlag, default off) builds per-column
records and a tile store; nothing is drawn and the step kernels and publish are untouched. `RAYLIBGAME_WATER_HF_CHECK=1`
(tests only) downloads the tile buffer each tick and compares every column with the C++ record. `FLUID_CPU=1` uploads all
tiles.
Record: one uint32 per brick column from `FluidKernel::ColumnRecord(col, above, below, filmMin)`: bits 0-11 surface (fill
units over the brick floor), 12-23 bed, 24-26 kind, 27-28 class (0 none, 1 simple, 2 complex, 3 generated), 29-30 run
continues into the brick below/above, 31 unused. Heights are brick-relative. Simple = one run of one kind, open above,
supported; none = dry, surface in the brick above, or a film under `WaterField::FilmMinFill()`. The C++ twin is a second
publish pass (not in publishBrick: border rows read neighbours). GPU twin: `columnRecord()` in fluid_flowpack.comp.
Tile store: 1024 tiles growing to 4096 (GUESS), 1032 uint32 each (4.26 MB at 1024); over capacity a brick stays on the marched
mesh. Tests: `FluidColumnRecord.*`, `FluidTiles.*`, scenarios `fluid/column-records` and `-cpu`. Untested: tile growth
past 1024, other kinds, quiet -O3 timing.
`waterhf.cpp`/`.h` (#3449/#3451) is the height-surface RENDERING tile store the mesher and shader read - not a shallow-water solver, and `RAYLIBGAME_FLUID_HF` appears nowhere in src. The #3650 height-field hybrid is a decided design, not built (the #3650 entry in `docs/notes/decisions.md`); do not cite `waterhf.cpp` for HF-solver questions.
