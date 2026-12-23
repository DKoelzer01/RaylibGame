---
id: progression.contract-recipes-trailing-comments
title: "recipes.txt: a trailing comment on a recipe line parses safely; items.txt has no comment stripping"
kind: contract
area: progression
topics: [recipes, data, items]
sources: [src/engine/inventory.cpp:ItemDB::load, "src/engine/inventory.cpp:TEST(ItemDBData, EveryRecipeItemResolves)", resources/data/recipes.txt, resources/data/items.txt, "#1404"]
paths: [src/engine/inventory.cpp, resources/data/recipes.txt, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---

A comment in recipes.txt is a line whose first non-space character is `#`: ItemDB::load (src/engine/inventory.cpp) trims each line and skips blank and `#` lines; there is no other comment syntax.

A recipe line is `output_id count = in_id count, in_id count`. The first `=` splits it: the left side is read as two whitespace tokens (output id, count), and each comma-separated piece on the right is read as exactly two tokens (input id, int count). A third token on the left side (`lv_motor 1 blueprint_lv_motor = ...`, #1614) is the recipe's `variant`: the blueprint item whose team-wide `get` (recipe_unlocks.txt `<output>#<blueprint>`) makes it known, so it is not a comment slot. Tokens after the last count on a right-side piece are ignored, so a trailing `# note` after the last count is safe; a piece with count <= 0, or no second token, is silently dropped. The recipe is kept only if the output id and every input id resolve in items.txt, otherwise it is dropped with a "recipes: unknown item" warning.

TEST(ItemDBData, EveryRecipeItemResolves) re-parses recipes.txt and checks only the first token of each comma-separated piece against ItemDB::find, so a trailing comment after a complete `id count` piece does not fail it. A piece that is only a comment fails: a trailing comma before `#` makes `#` the piece's first token, checked as an item id. Some shipped recipes.txt lines carry a trailing `# GUESS` comment after a complete piece (for example `launch_pad`, `pressure_seal_module`).

items.txt gets no comment stripping beyond whole-line `#`: Split('|') trims each column but keeps `#` text, and the fifth column is the description taken literally, so a trailing `# ...` there becomes part of the item's description.
