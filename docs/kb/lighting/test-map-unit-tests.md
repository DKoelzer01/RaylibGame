---
id: lighting.test-map-unit-tests
title: "Test map: unit tests of the area"
kind: test-map
area: lighting
topics: [unit-tests, gtest]
sources: [src/engine/artdraw.cpp, src/space/toolwear.cpp, src/engine/lightgrid.cpp, src/engine/composed.cpp, src/engine/itemdata.cpp, src/engine/translucent.cpp, src/engine/particles.cpp, src/engine/scene.cpp, src/space/spellfx.cpp, src/space/wardfx.cpp, src/space/machinemodels.cpp]
paths: [src/engine/lightgrid.cpp, src/engine/composed.cpp, src/engine/itemdata.cpp, src/space/spellfx.cpp, src/space/wardfx.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
GoogleTest blocks sit at the bottom of each .cpp under `RAYLIBGAME_UNIT_TESTS`; they run in hosted CI on PRs that change code (`game_tests`). Combat, creature and projectile suites: `lighting.test-map-unit-tests-combat`. Names below were read on staging by the first pass; this pass re-checked Composed, ItemData and ToolWear only.

- **LightGrid** (lightgrid.cpp, 6): `OpenSpaceFalloffIsChamferedKeepsItsColourAndEndsAtTheReach`, `TheBrighterLightWinsAndTiesDoNotDependOnOrder`, `AWallStopsLightAndItGoesAroundTheEdge`, `RemovingASourceDarksItsLightAndKeepsTheOther`, `DigAndFillMatchARebuild`, `ASourceInsideASolidCellStillShinesOut`.
- **Composed** (composed.cpp, 7): `DefaultPartsReproduceTodaysTools`, `StatsFollowTheParts`, `HammerTierAndWear`, `ConvertInventoryMovesOldToolsAndTheirWear`, `AssemblyFromPartItems`, `NamesAndPartsForTheUi`, `UnknownsAreNotValid`.
- **ItemData** (itemdata.cpp, 2): `SetGetAndRemove`, `ValuesAreSanitizedForSavesAndProtocol`.
- **ToolWear** (src/space/toolwear.cpp): `ComposedToolsWearInTheirOwnRecord`.
- **Translucent**: `FlushOrderIsFarToNearAndStableForTies`.
- **Particles**: `NearTheEyeTheyFadeOut`.
- **RenderOriginScope** (scene.cpp): `TheAtmosphereMovesWithTheOrigin`.
- **SpellFx** (6): `LoadsTheBurstTableAndRejectsBadLines`, `LoadsMarksAndListsEveryCode`, `TrailsByRowElseTheDefault`, `LightsLastTheirTimeAndFade`, `BurstRingsGrowFadeAndEnd`, `WindUpGlyphsLightInTurnAndTheFlashEnds`.
- **WardFx** (2): `RipplesRunOutFadeAndEnd`, `RunesBreatheAndFlashOnTrigger`.
- **MachineLook**: `FromTheFactoryStatusAndItsGlow`.
- **ArtTint** (artdraw.cpp, 2): `FourMaterialsAndTheRestUntinted`, `TheFirstFieldsStillWorkAlone`.

**Not unit-tested:** `drawScene`, the scene target, sky LUTs, shadows, streaming. Scenarios and captures guard those.

**Writing one:** pure logic gets a `TEST(Suite, SentenceLikeName)`; code that needs only `renderOrigin` uses `UnitTest::FieldOnlyScene()`. With code_worker, a test+fix chunk sets `must_fail_on_base=true`.
