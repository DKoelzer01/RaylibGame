---
id: progression.test-map-factory-unit
title: Unit tests in the Factory suite (src/engine/factory.cpp)
kind: test-map
area: progression
topics: [tests, factory, unit, determinism]
sources: [src/engine/factory.cpp, docs/notes/testing.md]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-A, kb-review-set-D
status: reviewed
---
GoogleTest blocks at the bottom of `src/engine/factory.cpp` under `RAYLIBGAME_UNIT_TESTS`: suite `Factory`, 49 tests.
They run in hosted CI (`game_tests`) and in the sandbox (`tools/sandbox.sh '$TESTS --gtest_filter=Factory.*'`). Names
are exact; what each asserts is its name (bodies not read one by one). Full list: `code_grep '^TEST\(Factory,'`.

- **Determinism:** `PlotsTickedOnFourWorkersMatchOneWorker`, `SleepingMachinesAndNetworksChangeNothingButTheTime`,
  `AClientsBeltReplicaMatchesThePlotEveryStep`.
- **Summary:** `AFarPlotMeasuresThenEntersSummaryWithItsCaps`, `TheSummaryNeverMakesMoreThanTheFullSimAndNotMuchLess`,
  `TheSummaryNeverMakesMoreThanTheFullSimWithLongCrafts`, `LeavingNearAtAnyTimeKeepsTheNearCaps`,
  `SkipTicksLetsASummaryPlotCatchUpAndMovesAMeasuringWindow`, `APlotSavedInTheSummaryGoesOnInItWhenLoadedFar`.
- **Power:** `AnOverloadedPowerNetSlowsItsMachinesNearThePlayerAndDoesNotStallThem`, `ACableCarriesItsCapacity`,
  `ParallelCablesCarryMore`, `AMachineWithFullOutputsDrawsNoPower`.
- **Chests, items with data:** `AChestKeepsFractionsAndGivesThemBack`, `ABrokenChestGivesBackEveryStackExactly`,
  `AChestKeepsAnItemsRecordAndOnlyADisassemblerTakesOne`, `AMachineMakesComposedCopiesAndConveyorsLeaveRecordsAlone`,
  `AnAnvilRepairsACopyAndTakesAGemOut`.
- **Belts:** `AChestLoadsABeltThatFeedsAnotherChest`, `ABeltBacksUpSavesAndGivesItsItemsBackWhenChanged`,
  `ASideBeltMergesIntoAnother`.
- **Tiers, assembler:** `AHigherTierMachineOverclocksALowerRecipeAndALowerOneRefusesAHigherRecipe`,
  `AnAssemblerSetToDisassembleGivesBackPartsAtItsTiersYield`, `AnLvAssemblerMakesCircuitsAndWaitsWhenSetToDisassemble`,
  `TheOreSplitGivesHalfAgainAtLvAndTwiceAtMv`.
- **Multiblocks:** `AFormedStructureRunsParallelRecipesFromItsPooledHatches`, `StructuresSharingAnInputHatchStartInTurn`,
  `AStructureReservesItsOutputsRoomAtTheStart`, `AnEnergyHatchSharedByTwoStructuresSlowsBothEvenly`,
  `AStructuresJobsSaveAndARemovedControllerGivesBackItsClaimedInputs`,
  `AStructureGivesItsRecipesChanceOutputsExactlyAndSavesThem`, and three `ALargeBoiler...` tests.
- **Rotation machines:** `ASteamEngineDrivesAPressAndADynamoAndAMotorTurnsAShaft`,
  `ATripHammerWorksBloomsAndAMixerMakesBronzeDust`, `ARotaryPumpMakesWaterAtItsShaftSpeed`,
  `ASteamLabResearchesWhileItsShaftTurns`, `ABloomeryWithBellowsAndAnAnvilMakeIron`.
- **Exact chances:** `ARotarySieveGivesItsChanceOutputsExactly`, `HostStonesGiveTheirGemsAsARareByproduct`.
- **Data coverage:** `EveryOreKindHasARecipeThatTakesIt`, `EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal`,
  `EachAlloyOfTheMaterialColumnIsMadeByItsTier`.
- **Alternates, caches, drills:** `AnAlternateRecipeRunsOnlyWhereChosenAndIsSaved`,
  `ACachesLockChargesAtItsCapAndVoltage`, `AJoinedClientReadsACachesChargeFromTheHostsView`,
  `DrillsShareAFiniteDepositPayItsGradeAndStopDepleted`, `TheLvBoreholeRigDrillsOneOreEveryTwoSeconds`.
- **Save bytes:** `TheFixtureSaveBytesMatchTheGoldenPinnedBeforeTheNameChange`, `SaveWritesEveryTagInTheSameBytes`
  compare `Factory::Save` output with a golden text. Before a save-path refactor, run them on the base; do not edit a
  golden to fit the refactor.

**Bit-exact** (from the test names; `(unverified)` beyond that): the factory state across 1 and 4 workers and with
sleep on or off; a client's belt replica against the plot every step. Other suites:
`progression.test-map-unit-engine-suites`, `progression.test-map-research-magic-unit`.

**Helpers reachable from the test block (2026-12-12).** The block at the bottom of `factory.cpp` can call directly: `LoadRecipes()`, `MbReset()`, `ApplyLayout(const LayoutMsg&)`, `BeltLayout(types, belts)` (returns a LayoutMsg for body 9, plot 7), `FindPlot(body, plot)`, `TickPlot(ps, 1, made, active)`, `AddItems(Stack*, n, item, count)`, `kChestSlots`, `tables.item("stone")` and the anon per-plot `StateHash(ps)`: multi-plot determinism and hash tests need no world.

**Driving the real sim thread from gtest.** `LoadRecipes()`; `Factory::Start()` spawns the simulation thread (idempotent, factory.h); push a manual LayoutMsg onto the layoutQueue under `lock_guard(queueMutex)`; `Factory::WaitTicks(n)` waits; the public `InsertSlot`/`Insert`/`TakeSlot`/`Extract` move items; read the global `results` under `viewMutex`. Pattern: the existing Factory test AChestKeepsFractionsAndGivesThemBack. Limits: SimLoop processes ItemMsg kind branches inline, `MachineView::inFresh` carries stack freshness, Sync needs a Scene&. Near plots tick every tick; far plots once a second in 20x steps, so assert ranges, not exact counts.

**Asserting on published views.** Most view getters (working, stalled, unpowered, work rate, chests, anvils, rotation, belts) are filled by the sim thread's publish pass, and only for plots that are near (`PlotSim::nearPlayer`, default true); tank and pump views cover every plot. A test that only calls `ApplyLayout` and `TickPlot` publishes nothing: use the real-thread pattern above, or inside factory.cpp call `ScanMachineViews` then `ApplyMachineViews` for the machine views.

**Argument order.** `Factory::InsertSlot(body, plot, part, item, count, slot, to, centi, data, fresh)`: the machine slot is the 6th argument and freshness is last (-1 = untracked). `Factory::TakeSlot(body, plot, part, slot, which, to)`: `which` is 0 inputs, 1 outputs, 2 fuel.

**No unit coverage of the rebuild.** `Factory::Sync` is never called from the unit tests (its only callers are src/space/main.cpp and the gameui.cpp test helpers), so its per-plot layout rebuild block has no unit coverage (scenarios exercise it through main.cpp's loop). Tests that build a layout with the `TestChains` helper (and `FactoryView.ChestFreshnessReachesThePublishedView`, via `OracleLayout`) pass the hand-built `LayoutMsg` straight into `ApplyLayout`; the chest tests (`AChestKeepsFractionsAndGivesThemBack`, `ABrokenChestGivesBackEveryStackExactly`, `AChestKeepsAnItemsRecordAndOnlyADisassemblerTakesOne`) DO call `Factory::Start()` and push onto `layoutQueue` under `lock_guard(queueMutex)` - the pattern already documented under 'Driving the real sim thread from gtest' above. A spec that wants to test the rebuild must call an extracted pure function (e.g. a `LayoutFor`), not `Sync`.
