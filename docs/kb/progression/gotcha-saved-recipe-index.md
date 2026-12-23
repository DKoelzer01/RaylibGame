---
id: progression.gotcha-saved-recipe-index
title: A saved machine stores its recipe as a table index, checked on load by machine type and first output name
kind: gotcha
area: progression
topics: [saves, recipes, data]
sources: ["#3001", src/engine/factory.cpp:Save, src/engine/factory.cpp:ApplyLayout, src/engine/factory.cpp:LoadRecipes, "src/engine/factory.cpp:TEST(Factory, SavedRecipeNameChecksTheIndexOnLoad)"]
paths: [src/engine/factory.cpp, resources/data/machine_recipes.txt, resources/data/forms.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
**Trap.** `Factory::Save` writes each machine as `m <plot> <part> <recipe> <progress> ...`. `<recipe>` is the index into the loaded table: `machine_recipes.txt` rows in file order, then the `forms.txt` recipes, then `gFactoryExtraRecipes` (`LoadRecipes`). A row added or removed shifts later indices.

**Guard (#3001).** The save also writes `rn <first output name>`. `ApplyLayout` drops an index that is out of range or another machine's recipe, and, with `rn` present, one whose first output differs. A save without `rn` gets only the range and machine checks. `cap` tokens are checked by range, machine and output name; `mbjob` by range and output name.

**What is left.** A shifted index that lands on another recipe of the same machine with the same first output is accepted. A dropped craft is not looked up again by name, so a PR that adds, removes or reorders rows still says "mid-craft machines may reset".
