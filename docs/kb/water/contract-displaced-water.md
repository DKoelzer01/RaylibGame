---
id: water.contract-displaced-water
title: Ground added into wet cells pushes the fluid into neighbouring cells
kind: contract
area: water
topics: [fluids, terrain-edits, ledger]
sources: ["src/engine/fluid.cpp:PlaceOwed", "src/engine/fluid.cpp:kDisplaceUp", "src/engine/fluid.cpp:Classify", "#3394", "PR #3400", "tests/scenarios/fluid_displaced.cpp"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-3893-g2
status: draft
---
Rulings (user, 2026-12-09, #3394): "displaced into neighboring cells", "all fluids displace".

An edit that ADDS ground (terrain edit, a part, a river dam via `MaybeRelease`) sets `Brick::displace`. `Classify` with
`keepFill` and `displace` lists each cell's lost units and fluid kind in `Brick::lost` (old source cells are never
listed: a source is infinite). The step job moves the lists into `Site::owed` and, once the site has nothing pending, `PlaceOwed` pushes them:
per column and kind in a fixed order (no hash order), up the own column from the lowest lost cell (`kDisplaceUp` = 64
cells = 16 m), then side columns at |dx|+|dy| 1..3, into open cells that are not solid, source or sink and do not hold
another kind (kinds never mix), and only into bricks that already exist. What fits nowhere is the ledger cause
`Fluid::Ledger::displaced`, so volume = before - displaced exactly (fill units). Edits that add no ground (lava crust,
digs, loads) list nothing: fluid a cell can no longer hold is not moved. So lava cooling to rock still consumes its
cell's lava: cooled lava IS the rock (`fluid/lava-water` depends on it).
Owed water waiting for classification is not saved. Order, reach and which cells are skipped are the implementer's
guesses (decisions.md 2026-12-09).
Tests: `FluidReclassify.*`, scenarios `fluid/displaced`, `fluid/mass-ledger`. Replaces the earlier behaviour
"displaced water is destroyed" (do not write specs on that).
