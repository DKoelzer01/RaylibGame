---
id: progression.recipe-add-machine
title: How to add a machine or a machine recipe
kind: recipe
area: progression
topics: [factory, machines, recipes, data]
sources: [src/engine/plots.h:PartType, src/engine/plots.h:IsMachine, src/engine/plots.cpp:PartMachineName, src/engine/plots.cpp:PartCells, src/engine/plots.cpp:PartCostItem, src/engine/factory.cpp:LoadMachineDefs, src/engine/factory.cpp:LoadRecipes, tools/ci/protocol_reservations.txt, src/engine/netproto.h:NetPart, src/space/machinemodels.cpp, src/space/machinesounds.cpp, src/space/progression_test.cpp]
paths: [src/engine/plots.h, src/engine/plots.cpp, resources/data/machines.txt, resources/data/machine_recipes.txt, tools/ci/protocol_reservations.txt, src/space/machinemodels.cpp, src/space/machinesounds.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
**A new recipe on an existing machine** (data only):
1. Check the items exist in `items.txt`.
2. Add a row to `resources/data/machine_recipes.txt`: `machine | outputs | inputs | ticks | EU per tick [| tier]`.
   A machine's rows are not one block; file order decides ties, and any new row shifts saved recipe indexes
   (`progression.gotcha-saved-recipe-index`).
3. If research should gate it, add `recipe:<output>` to a node's `unlocks` in `research.txt`.
4. Test with a `TEST(Factory, ...)` in `src/engine/factory.cpp` or a scenario; `Factory.EveryOreKindHasARecipeThatTakesIt`
   and `Factory.EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal` check data coverage.

**A new tier of an existing machine:** a `machine` line in `machine_tiers.txt` and its recipe in
`machine_tier_recipes.txt`. No new part type.

**A new machine part** (a protocol change: manual edit, not code_worker alone). Traced on staging through
`PartType::LvBoreholeRig`:
1. `src/engine/plots.h`: append to `enum class PartType` before `Count` (`progression.invariant-part-types-append`);
   add it to `IsMachine` (enum ranges), and to `IsRotationPart` if a shaft drives it.
2. `src/engine/plots.cpp`: `kPartSaveNames` (same position; a `static_assert` fails the build if missing), `PartName`,
   `PartMachineName` (the `machines.txt` name), and its footprint case in `PartCells` (no case = no cells).
   `PartCostItem` falls back to the machine name, so the item id should equal it.
3. Data: `machines.txt` row, `machine_recipes.txt` rows, `items.txt`, `recipes.txt` (hand recipe), a gate in
   `recipe_unlocks.txt` or `machine:<part>` on a research node; optional `tiers.txt` task, `machine_tiers.txt`
   successor, `models.txt` (`model part:<item> <file>.glb`).
4. Reserve the next number in `tools/ci/protocol_reservations.txt`, bump `kNetProtocol`, add to the history comment
   in `src/engine/netproto.h`.
5. `src/space/machinemodels.cpp` (drawn details) and `machinesounds.cpp` (its hum; default silent).
6. Tests: a unit test, a `factory/<name>` scenario, and a step in `src/space/progression_test.cpp` (`--test-progression`).

**Automatic, nothing to edit:** hotbar and build placement, Help pages and the research gate find the part through
`PartCostItem` / `PartMachineName` (`src/space/hotbar.cpp`, `buildtool.cpp`, `helpmanual.cpp`, `researchgate.cpp`).

**Not traced:** special machine screens in `src/space/gameui.cpp`, colour and pattern overrides (`PartColor`,
`PartPatternOf` have defaults), and what a non-2x2x2 machine needs.
