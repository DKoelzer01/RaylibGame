---
id: progression.gotcha-materials-shape-without-input-form
title: A materials.txt form that is a shape but lacks its rule's input form gives an item with no recipe
kind: gotcha
area: progression
topics: [items, recipes, forms, data-files]
sources: ["#1415", "src/engine/forms.cpp:Forms_Generate", "src/engine/inventory.cpp:ItemDB::load", "src/engine/factory.cpp:TEST(Factory, EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal)", "resources/data/forms.txt", "resources/data/materials.txt"]
paths: [resources/data/materials.txt, resources/data/forms.txt, src/engine/forms.cpp, src/engine/inventory.cpp, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
ItemDB::load (src/engine/inventory.cpp) creates an item `<id>_<form>` for every form a materials.txt row lists, but Forms_Generate (src/engine/forms.cpp) expands a forms.txt rule only when the material's forms column contains both the rule's shape and every form it consumes; otherwise no FormRecipe is made. A row that lists a shape but not the input form that shape's hand rule consumes (e.g. `plate` without `ingot`) yields an item with no recipe, unless recipes.txt writes one. TEST(Factory, EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal) (src/engine/factory.cpp) expects a hand recipe for every item whose id suffix is a Forms_Shapes() shape, so such a row fails that guard rather than the generator. forms.txt names the shapes plate, rod, wire, gear, screw, spring; ore-side forms (ore, crushed, purified, dust) are not shapes. The safe list for a new material without an ore chain is `dust ingot plate rod wire` (nickel and aluminium rows): hand plate 2 ingots, rod 1 ingot, wire 2 out of 1 ingot.
