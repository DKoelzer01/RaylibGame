---
id: progression.contract-hand-recipes-auto-generated
title: Hand-form recipes are auto-generated from materials.txt rows; recipes.txt only overrides
kind: contract
area: progression
topics: [recipes, forms, data, items]
sources: [src/engine/inventory.cpp, src/engine/forms.cpp, resources/data/forms.txt, resources/data/materials.txt, "#1614"]
paths: [src/engine/inventory.cpp, src/engine/forms.cpp, resources/data/forms.txt, resources/data/materials.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---

Hand recipes for the component shapes with a `hand` rule in forms.txt are generated from data; no recipe file needs to list them.

The pipeline (ItemDB::load, src/engine/inventory.cpp). Items load in order: items.txt rows, then generated items from materials.txt (a row of the form `id | Name | r,g,b | forms` creates `<id>_<form>` items for each form listed; an items.txt entry wins), then recipes.txt (unknown input or output ids are dropped with a warning), then generated hand-form recipes.

Generation (ItemDB::load + Forms_All). `Forms_All()` (src/engine/forms.cpp) expands the hand and machine rules of forms.txt per materials.txt row: a rule `hand <shape> | <n> = <form> <n>, ...` applies only if the material's forms column contains the shape. The output is `<material>_<shape>`, the inputs are `<material>_<form>` (or a fixed item written `item:<id>`), and each input form must exist on the material or no recipe is made. ItemDB::load then adds a generated hand recipe only if: it is a hand rule (machine rows are skipped - the factory sim turns those into machine recipes, src/engine/factory.cpp); no existing recipe already outputs that output (recipes.txt wins, generation skips it); the output item exists; and every input resolves. Generated recipes are flagged formShape.

Guard. `TEST(Factory, EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal)` (src/engine/factory.cpp) asserts every component shape has a hand recipe and that machines save metal.
