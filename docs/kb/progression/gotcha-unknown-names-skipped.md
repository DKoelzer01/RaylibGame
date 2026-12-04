---
id: progression.gotcha-unknown-names-skipped
title: Unknown machine names in data are skipped silently
kind: gotcha
area: progression
topics: [data, machines, recipes]
sources: [src/engine/factory.cpp:LoadMachineDefs, src/engine/factory.cpp:LoadRecipes, src/engine/plots.cpp:PartMachineName]
paths: [src/engine/factory.cpp, src/engine/plots.cpp, resources/data/machines.txt, resources/data/machine_recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
**Trap.** `LoadMachineDefs` maps each `machines.txt` name to a part through `PartMachineName`; a name no part returns is
skipped with no error. `LoadRecipes` skips a `machine_recipes.txt` row whose machine is unknown, and rows with fewer
than 5 columns, the same way. An unknown power word in `machines.txt` silently means `none`.

**Symptom.** A new machine is placed, shows its screen, and never works or has no recipes; or a recipe "does not exist"
in game though the row is in the file. Nothing in the log points at the typo.

**Cause seen in data.** The part's data name differs from its enum name: `Saw` is `mechanical_saw`, `Press` is
`mechanical_press`, `Motor` is `electric_motor`.

**What to do.** Copy the machine name from an existing row or from `PartMachineName`. After a data change, assert the
recipe in a unit test (`Factory::RecipeList`) instead of trusting the file. A new part also needs `IsMachine`
(`progression.recipe-add-machine`).
