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
verified: 2026-12-04 b5be3c6c Progression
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

**Bit-exact** (from the test names; `(unverified)` beyond that): the factory state across 1 and 4 workers and with
sleep on or off; a client's belt replica against the plot every step. Other suites:
`progression.test-map-unit-engine-suites`, `progression.test-map-research-magic-unit`.

**Helpers reachable from the test block (2026-12-12).** The block at the bottom of `factory.cpp` can call directly: `LoadRecipes()`, `MbReset()`, `ApplyLayout(const LayoutMsg&)`, `BeltLayout(types, belts)` (returns a LayoutMsg for body 9, plot 7), `FindPlot(body, plot)`, `TickPlot(ps, 1, made, active)`, `AddItems(Stack*, n, item, count)`, `kChestSlots`, `tables.item("stone")` and the anon per-plot `StateHash(ps)`: multi-plot determinism and hash tests need no world.
