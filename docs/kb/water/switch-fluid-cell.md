---
id: water.switch-fluid-cell
title: "RAYLIBGAME_FLUID_CELL: the fluid cell edge, default 0.25 m"
kind: switch
area: water
topics: [fluids, env, cell-size, saves]
sources: [src/engine/waterfield.cpp:WaterField::CellSize, src/engine/fluid.cpp:Fluid::Load, src/engine/fluid.cpp:MaxBricks, "docs/notes/decisions.md 2026-11-17 #714", "#642"]
paths: [src/engine/waterfield.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: reviewed
---
`WaterField::CellSize()` reads `RAYLIBGAME_FLUID_CELL` once (metres). Default **0.25** (user, 2026-11-17, #714); a
value outside (0.05, 4] falls back to 0.25. `RAYLIBGAME_FLUID_CELL=1` is the old 1 m grid, opt-in.

Derived from it: a site's reach in bricks (`SiteBricks`) and its brick cap (`MaxBricks`), the settle tolerance
(`kSettleDiff`), the film lift, the kernel's `units` / `hu` (`Params::setCell`), take and pour volumes. A kind's
`minSpread` (fill units, `resources/data/fluids.txt`) is not rescaled.

Saves record the cell size (`water N cell 0.2500`). `Fluid::Load` reads but **drops** sites saved at another size, and
their river flow state with them (#1674): the simulated water starts over from the world.

Confirmed by the user; do not change the default. A new constant in cells or fill units must be derived from
`CellSize()`, not written for 0.25 m.
