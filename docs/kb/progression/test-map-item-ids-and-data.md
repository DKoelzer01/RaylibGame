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
verified: 2026-12-22 ce0e85ca kb-batch-11
status: draft
---
`ItemDB::load` (`src/engine/inventory.cpp`) builds `byId[d.id] = itemList.size()`: item ids are string keys, not positions,
so appending rows to the end of `resources/data/items.txt` is always safe (no test asserts absolute item counts or index
order).

The data-validation test for the shipped files is `ItemDBData.EveryRecipeItemResolves` (same file): it reads the raw
`recipes.txt` lines and expects every output and input id to resolve ("(#2386) unknown item '<id>' in recipe line").
`ItemDBExtra.ExtraTextKeepsWorldPartItemsResources` and `ItemDBExtra.MagicItemsAddWithoutReplacing` load `items.txt` and
assert specific magic ids. Run: `$TESTS --gtest_brief=1 --gtest_filter=ItemDBData.*:ItemDBExtra.*`. Unit tests live in the
`RAYLIBGAME_UNIT_TESTS` block of the .cpp they test, not in `tests/`.

**Reachability.** `--test-recipes` and `RecipeReach.EveryRecipeInputIsObtainable` share `RecipeReach_Compute`
(`src/space/recipereach.cpp`), which does not model code-only sources (alchemy essences, phials and potions, mana jars,
rot, salvage shards). A new item whose only source is code must be added to its `codeSourced` set there, not given a
made-up data recipe.
