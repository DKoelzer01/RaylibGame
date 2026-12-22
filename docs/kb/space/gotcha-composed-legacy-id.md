---
id: space.gotcha-composed-legacy-id
title: "A crafted composed tool also counts as its old id for tasks"
kind: gotcha
area: space
topics: [inventory, composed-tools, tasks]
sources: ["src/engine/inventory.cpp:Inventory::noteObtained", "src/engine/inventory.cpp:Inventory::addInstance", "src/engine/composed.cpp:Composed_LegacyId"]
paths: [src/engine/inventory.cpp, src/engine/composed.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-review
status: draft
---
`Inventory::addInstance` / `noteObtained` add `Composed_LegacyId(id, data)` to `obtained`, so a tool_pickaxe with a stone
head counts for `get stone_pickaxe 1`, and the pickup line shows the old name. Guide text may name the legacy id as a task
target but must not say a recipe makes it. A bronze hoe and a flint pickaxe have no legacy id.
Counting composed cells: `space.gotcha-inventory-count-composed`.
