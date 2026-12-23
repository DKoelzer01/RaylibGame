---
id: progression.gotcha-materials-txt-items
title: materials.txt generates items that are not in items.txt; unknown recipe ids are dropped with a warning
kind: gotcha
area: progression
topics: [items, recipes, data-files]
sources: ["src/engine/inventory.cpp:ItemDB::load", "resources/data/materials.txt", "resources/data/recipes.txt", "#812", "#1858"]
paths: [src/engine/inventory.cpp, resources/data/items.txt, resources/data/recipes.txt, resources/data/materials.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-A
status: draft
---
`ItemDB::load` (src/engine/inventory.cpp) reads `materials.txt` next to items.txt: one line per material makes its
family of items with ids `<material>_<form>` (ore, crushed, purified, dust, ingot, plate, wire...). So `copper_ingot` is a
real item although no line of items.txt names it: do not conclude an id is missing from a grep of items.txt. A material gets only the forms its line lists, and an items.txt row with the same id wins over the generated item (use one for a real description or colour, or for an `_ore` of a material without the `ore` form).

recipes.txt (`output count = input count, input count ...`) holds the hand-craft recipes only. A recipe line whose output
or an input is unknown is DROPPED with a `LOG_WARN("Items", "recipes: unknown item ...")`; nothing fails, so a typo loses
the recipe silently unless a test asserts it exists. Data-check pattern: `UnitTest::EnsureItemDB()`, then
`itemDB.find(id)` and a loop over `itemDB.recipes()` for `r.output == id`.

items.txt lines are pipe-separated with at least 5 fields (id, name, kind, rgb, desc); a shorter line is skipped with a `LOG_WARN` (`ItemDB::load`). The kind column: `tool` (or the legacy `1`) is a Tool, `block` a Block, anything else a Resource. A part whose `PartItemIsBlock` has its cost items upgraded to Block (#812); the magic_items extra load (#1858) must not change a kind, and world-only parts stay Resource. Stack size follows the kind only (`progression.contract-item-kind-stack`). Pinned by `ItemDBExtra.MagicItemsAddWithoutReplacing` (mana_siphon, research_table Block; jar_storm Resource) and `ItemDBPartCost.BuildMaterialStaysResource`.

recipes.txt can list one output more than once (`fibre` from wool and from cactus), so a tool that expands a requirement to raw items must pick one (`balance/t0-hand-gather-cap`, tests/scenarios/balance_t0_hand_gather_cap.cpp, takes the first).
