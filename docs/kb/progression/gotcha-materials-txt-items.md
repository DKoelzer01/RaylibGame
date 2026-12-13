---
id: progression.gotcha-materials-txt-items
title: materials.txt generates items that are not in items.txt; unknown recipe ids are dropped with a warning
kind: gotcha
area: progression
topics: [items, recipes, data-files]
sources: ["src/engine/inventory.cpp:ItemDB::load", "resources/data/materials.txt", "resources/data/recipes.txt"]
paths: [src/engine/inventory.cpp, resources/data/items.txt, resources/data/recipes.txt, resources/data/materials.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`ItemDB::load` (src/engine/inventory.cpp) reads `materials.txt` next to items.txt: one line per material makes its
family of items with ids `<material>_<form>` (ore, crushed, purified, dust, ingot, plate, wire...). So `copper_ingot` is a
real item although no line of items.txt names it: do not conclude an id is missing from a grep of items.txt.

recipes.txt (`output count = input count, input count ...`) holds the hand-craft recipes only. A recipe line whose output
or an input is unknown is DROPPED with a `LOG_WARN("Items", "recipes: unknown item ...")`; nothing fails, so a typo loses
the recipe silently unless a test asserts it exists. Data-check pattern: `UnitTest::EnsureItemDB()`, then
`itemDB.find(id)` and a loop over `itemDB.recipes()` for `r.output == id`.
