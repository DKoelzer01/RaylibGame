---
id: water.switch-water-hf
title: RAYLIBGAME_WATER_HF, GPU water surface column records and tiles (drawn only with a second switch)
kind: switch
area: water
topics: [gpu, water-mesh, switches]
sources: ["src/engine/fluidkernel.cpp:ColumnRecord", "src/engine/waterhf.cpp", "#3450", "#3449", "PR #3501"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluid.cpp, src/engine/waterhf.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck
status: draft
---
Phase 1 of the GPU water surface (design #3449). `RAYLIBGAME_WATER_HF=1` (EnvFlag, default off) makes the publish build
per-column records and a tile store (fluid.cpp). On its own it draws nothing; `RAYLIBGAME_WATER_HF_DRAW=1` (also default
off) draws the tiles (#3451, `src/engine/waterhf.cpp`). `RAYLIBGAME_WATER_HF_CHECK=1` (tests; acts only in lockstep)
downloads the tile buffer each tick and compares every column with the C++ record.
Record: one uint32 per brick column from `FluidKernel::ColumnRecord(col, above, below, filmMin)`: bits 0-11 surface (fill
units over the brick floor), 12-23 bed, 24-26 kind, 27-28 class (0 none, 1 simple, 2 complex, 3 generated), 29-30 run
continues into the brick below/above, 31 unused. Heights are brick-relative. Simple = one run of one kind, open above,
supported; none = dry, surface in the brick above, or a film under `WaterField::FilmMinFill()`. The records are computed
in a second publish pass (not in publishBrick: border rows read neighbours). (The GPU twin in fluid_flowpack.comp is
deleted, #4907.) Tile store: 1024 tiles growing to 4096 (GUESS), 1032 uint32 each (4.23 MB at 1024); over capacity a
brick stays on the marched mesh. Tests: `FluidColumnRecord.*`, `FluidTiles.*` (includes growth to 4096), scenarios
`fluid/column-records` and `-cpu` (the same run twice).
`waterhf.cpp`/`.h` (#3449/#3451) draws the height surface from the tiles - it is not a shallow-water solver, and `RAYLIBGAME_FLUID_HF` appears nowhere in src. The #3650 height-field hybrid is a decided design, not built (the #3650 entry in `docs/notes/decisions.md`); do not cite `waterhf.cpp` for HF-solver questions.
