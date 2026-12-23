---
id: progression.test-map-item-ids-and-data
title: Item ids are string-keyed (append-safe); ItemDBData::EveryRecipeItemResolves validates shipped data
kind: test-map
area: progression
topics: [items, tests, data]
sources: [src/engine/inventory.cpp:ItemDB::load, src/engine/inventory.cpp:ItemDBData, "#3790"]
paths: [src/engine/inventory.cpp, resources/data/items.txt, resources/data/recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab67 kbp3-g2
status: draft
---
`ItemDB::load` (`src/engine/inventory.cpp`) builds `byId[d.id] = itemList.size()`: item ids are string keys, not positions,
so appending rows to the end of `resources/data/items.txt` does not break a test by position (no test asserts absolute
item counts or index order). An id must be new: in `items.txt` a second row with an existing id silently takes over the first (`ItemDB::load`); an extra file's duplicate row is skipped (`loadExtraText`) (`ItemDBData.NoItemIdIsDefinedTwice` checks `items.txt` and `magic_items.txt`).

`ItemDBData.EveryRecipeItemResolves` (same file) reads the raw `recipes.txt` lines and expects every input id to
resolve ("(#2386) unknown item '<id>' in recipe line"); it does not check the output id. A line `ItemDB::load` drops
(unknown item, output included, or no inputs) fails `RecipeReach.EveryRecipeInputIsObtainable` through `db.rejected()`.
`ItemDBExtra.MagicItemsAddWithoutReplacing` asserts specific magic ids;
`ItemDBExtra.ExtraTextKeepsWorldPartItemsResources` that an extra load keeps the parts' items' kinds. Run: `$TESTS --gtest_brief=1 --gtest_filter=ItemDBData.*:ItemDBExtra.*`. Unit tests live in the
`RAYLIBGAME_UNIT_TESTS` block of the .cpp they test, not in `tests/`.

**Reachability.** `--test-recipes` and `RecipeReach.EveryRecipeInputIsObtainable` share `RecipeReach_Compute`
(`src/space/recipereach.cpp`), which does not model code-only sources (alchemy essences, phials and potions, mana jars,
rot, salvage shards). A new item whose only source is code must be added to its `codeSourced` set there, not given a
made-up data recipe.
