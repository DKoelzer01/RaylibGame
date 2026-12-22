---
id: space.gotcha-inventory-count-composed
title: "Inventory::count skips composed cells: a crafted tool counts 0"
kind: gotcha
area: space
topics: [inventory, playtester, composed-tools]
sources: ["src/engine/inventory.cpp:Inventory::count", "src/space/ptaction.cpp:PtAct_CountCells", "#3201"]
paths: [src/engine/inventory.cpp, src/space/ptaction.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck
status: draft
---
`Inventory::count(id)` sums `centi` / 100 (whole items) over slots that are non-empty, have NO data (`!s.hasData()`) and match `ItemMatches(id, s.id)` (so it
also honours the any_planks/any_log/any_stone wildcards). A composed item (tool_pickaxe with a head material in `data`) has data, so
`count("tool_pickaxe")` is always 0 after crafting one. The playtester printed "crafted tool_pickaxe x0" because of this.

Count composed cells with `PtAct_CountCells(grid, id, headMaterial)` (src/space/ptaction.cpp): it matches `cell.id == id` and skips the
head check when headMaterial is empty. Any before/after count around a craft of a composed class must use it, not `Inventory::count`.
