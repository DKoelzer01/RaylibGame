---
id: progression.recipe-blueprint-variant
title: Add a blueprint variant (cheaper recipe) for an assembly, data only
kind: recipe
area: progression
topics: [recipes, blueprints]
sources: [src/space/recipebook.cpp:RecipeBook_Unlocked, src/engine/inventory.cpp:ItemDB::load, resources/data/recipe_unlocks.txt, "#1614"]
paths: [src/space/recipebook.cpp, src/engine/inventory.cpp, resources/data/recipes.txt, resources/data/recipe_unlocks.txt, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-D
status: draft
---
No source change:
1. `items.txt`: a row `blueprint_<assembly>`.
2. `recipes.txt`: `<assembly> 1 blueprint_<assembly> = <cheaper inputs>`.
3. `recipe_unlocks.txt`: `<assembly>#blueprint_<assembly> | get blueprint_<assembly> 1`. With no entry the variant never unlocks.
4. Give the blueprint a source (for example a `loot.txt` line).

The research and tome gates test the output name, so a node that gates the assembly gates the variant too. Hand-craft planning tries a known variant before its base; disassembly ignores variants. The text after the id's last `_` must not be a forms shape (plate, rod, wire...), or `Factory.EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal` asks for a hand recipe for the blueprint.

Test pattern: the further-blueprints test in src/space/recipebook.cpp (item exists, variant cheaper than base, unlock entry present).
