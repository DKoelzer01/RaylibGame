---
id: progression.gotcha-saved-recipe-index
title: A saved machine stores its recipe as an unchecked table index
kind: gotcha
area: progression
topics: [saves, recipes, data]
sources: [src/engine/factory.cpp:Save, src/engine/factory.cpp:ApplyLayout, src/engine/factory.cpp:LoadRecipes, src/engine/factory.cpp:TickPlot]
paths: [src/engine/factory.cpp, resources/data/machine_recipes.txt, resources/data/forms.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
**Trap.** `Factory::Save` writes each machine as `m <plot> <part> <recipe> <progress> ...`. `<recipe>` is the index
into the loaded table: `machine_recipes.txt` rows in file order, then the `forms.txt` recipes, then
`gFactoryExtraRecipes` (`LoadRecipes`). `ApplyLayout` reads it back with `atoi`: no bounds check, no machine check, no
name check. (`cap` and `mbjob` tokens are checked by output name.)

**Symptom**. A row added or removed anywhere shifts every later index. A machine saved mid-craft then points at another recipe: its inputs are missing and the craft is cancelled
(items kept), or they fit and it finishes the wrong recipe once. An index past the table's end is read
out of bounds in `TickPlot`.

**What to do** (read from the code, not run). A PR that adds, removes or reorders rows says "mid-craft machines may reset". Saving the output name
instead is a save change: ask the area session.
