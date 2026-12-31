---
id: progression.filemap-component-cost-model
title: Where the #1614 component cost model and its report live
kind: filemap
area: progression
topics: [components, cost, ci]
sources: [src/engine/components.cpp:Components_Cost, src/engine/components.h, src/space/main.cpp, src/engine/factory.cpp, resources/data/gather.txt, "docs/notes/decisions.md", "#1614"]
paths: [src/engine/components.cpp, src/engine/components.h, src/space/main.cpp, src/engine/factory.cpp, resources/data/gather.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 kb-factcheck-3893
status: draft
---
The machine-component cost machinery (#1614) is in src/engine/components.cpp and components.h: CostModel (recipes plus gatherSeconds), Components_ParseGather (reads resources/data/gather.txt: gathering seconds per raw item) and Components_Cost(model, item, CostRoute::Hand / CostRoute::Best, &unknown), which walks the recipe graph from the item down to raw items. The report-only bench flag --component-costs is handled in src/space/main.cpp (its own if in the argv loop): it builds the model from itemDB.recipes() (hand) plus Factory::RecipeList() (machine), prints per-machine hand/best minutes and lists unknown raw items (10 s each). It never fails the build. docs/notes/decisions.md, block "Rulings 2026-11-22 (user)", bullet Machine components: **Budget is report only** - CI prints the per-machine minutes table, never fails on cost (structure still fails: hand recipe per step, plannable from raw, no cycles). That is the ruling: no workflow or tools script passes --component-costs. Structure tests that do fail CI include RecipeReach.EveryRecipeInputIsObtainable (src/space/recipereach.cpp) and, in the Factory suite in src/engine/factory.cpp, TEST(Factory, EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal) (every component shape has a hand recipe; every machine recipe for a shape takes less metal than the hand) and TEST(Factory, EachAlloyOfTheMaterialColumnIsMadeByItsTier).
