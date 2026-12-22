---
id: progression.multiblocks
title: Multiblock structures as factory machines
kind: subsystem
area: progression
topics: [factory, multiblocks, building]
sources: [src/engine/multiblock.h, resources/data/multiblocks.txt, src/engine/factory.cpp:MbStep, src/engine/factory.cpp:MbDemand, src/engine/factory.cpp:MbTakePower, "#1429", "#1763", "#2260", "decisions.md 2026-11-22", "decisions.md 2026-11-23"]
paths: [src/engine/multiblock.cpp, src/engine/multiblock.h, src/engine/factory.cpp, resources/data/multiblocks.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-B
status: reviewed
---
A multiblock is a shape of casings, hatches and one controller defined in `resources/data/multiblocks.txt` (`casing` and `hatch` part lines, then per structure `legend`, `layer`, `stretch`, `hatches <kind> min..max`, `machine`,
`parallel`, `fire <hatch kind>`). A wrench on the controller forms it
(`Multiblock_CheckController`, `Multiblock_SetFormed`); breaking a member unforms it.

**In the factory.** `Factory::Sync` sends controllers and hatches as machines with the formed member list
(`Multiblock_Members`). Formed, the structure runs its `machine`'s recipes as jobs:
- `MbDemand` (start of `TickPlot`) asks the energy hatches' nets for power; `MbTakePower` takes it; `MbStep` runs jobs.
- Up to `parallel` jobs at once (max 4 by ruling). Each job claims its inputs from the pooled input hatches at the start
  and **reserves its outputs' room at the start** (unlike a single machine).
- Hatches shared by two structures: inputs are served in turn (round robin); a shared energy hatch slows both evenly.
- Tier = the lowest volts of its casings and energy hatches.
- Hatch kinds: item_in, item_out, energy, fluid_in, fluid_out (the data also names rotation).
- Jobs and chance carries are saved (`mbjob <recipe index> <first output> <progress>`, `mbluck`); on load a job is kept
  only if the index still names a recipe with that first output. A removed controller gives back its claimed inputs
  (`Factory.AStructuresJobsSaveAndARemovedControllerGivesBackItsClaimedInputs`; test body not read).
- A large boiler (`machine boiler`) is stepped in `RotationStep`, not `MbStep`.
- `MbStart` tries the chosen alternate's rows first, then base rows; within a pass the first row in table order whose pooled
  inputs and output room fit starts. Other alternates never run (`progression.gotcha-multiblock-ignores-alt`). Test:
  `Factory.AStructureRunsItsChosenAlternateOnlyWhenChosen`.
- A plot with a formed structure enters the summary sim once measured (#1763 merged): `UpdateMode` has no `hasStructures` early return; its far nodes come from the measuring window (`progression.plot-modes-summary`).
- `Def(MbController)` is a default `MachineDef`: a structure's recipes, power and water are its `machine`'s, named by `m.mbMachine` (set at formation, `ApplyLayout`; default `PartType::Count`). Check `Def(m.mbMachine).power`, never `Def(m.type).power` - `MbBoiler` (water), `MbElectric` (power) and the summary's `nodeEu` all read the structure's machine that way.

**Data on staging:** large_tank, coke_oven_battery, large_macerator, large_boiler (#2260 (large boiler): fuel and water in by
hatches, heat saved).

**Order matters.** A placed casing, hatch or controller stores its index in the file's casing / hatch / controller list
in `Part::material`. Inserting or reordering those lines in `multiblocks.txt` changes what existing parts are; append.

**Do not** trust `multiblock.h`'s "no game code calls it yet" comment, and do not let a job consume inputs it has not
claimed. Tests: `Factory.AFormedStructureRunsParallelRecipesFromItsPooledHatches`,
`Factory.StructuresSharingAnInputHatchStartInTurn`, `Factory.AStructureReservesItsOutputsRoomAtTheStart`,
`Factory.AStructureRunsItsChosenAlternateOnlyWhenChosen`.
