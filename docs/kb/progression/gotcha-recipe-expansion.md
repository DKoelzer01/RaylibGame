---
id: progression.gotcha-recipe-expansion
title: "Expanding a requirement through recipes: outputs repeat, and legacy pickaxe ids have no recipe"
kind: gotcha
area: progression
topics: [recipes, data, tests, balance]
sources: [resources/data/recipes.txt, resources/data/machine_recipes.txt, resources/data/tiers.txt, tests/scenarios/balance_t0_hand_gather_cap.cpp, "#3671"]
paths: [resources/data/recipes.txt, resources/data/machine_recipes.txt, tests/scenarios/balance_t0_hand_gather_cap.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: draft
---
**Outputs repeat.** `recipes.txt` can have several hand recipes for one output (`fibre 2 = wool 1` and later
`fibre 2 = cactus 1`). A tool that expands a requirement into raw items must pick one, and the choice changes the totals.
The `balance/t0-hand-gather-cap` scenario takes the first occurrence, in `recipes.txt` and in `machine_recipes.txt`.

**No recipe line.** `tiers.txt` tasks ask for `stone_pickaxe` and `bronze_pickaxe`, but `recipes.txt` has no line for
either (pickaxes are assembled from parts). An expansion finds nothing for them: count each as a raw leaf, as the
scenario does, rather than failing or skipping it.
