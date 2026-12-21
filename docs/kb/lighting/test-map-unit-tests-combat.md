---
id: lighting.test-map-unit-tests-combat
title: Test map: unit tests for combat, creatures and projectiles
kind: test-map
area: lighting
topics: [unit-tests, gtest, combat, creatures, projectiles]
sources: [src/space/projectiles.cpp, src/space/creatures.cpp, src/space/melee.cpp, src/space/damage.cpp, src/space/defense.cpp, src/space/ranged.cpp, src/space/combat.cpp, src/space/animals.cpp, src/space/hostserver.cpp]
paths: [src/space/projectiles.cpp, src/space/creatures.cpp, src/space/melee.cpp, src/space/damage.cpp, src/space/defense.cpp, src/space/ranged.cpp, src/space/combat.cpp, src/space/animals.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 64d63488 delegate refresh (test names re-read on staging)
status: reviewed
---
`TEST(Suite, Name)` blocks at the bottom of each file; hosted CI runs them on every PR (`game_tests`). Names read on staging; what each asserts was not read beyond its name.

- **Projectiles** (projectiles.cpp, 17): `AFastShotDoesNotTunnelThroughAThinWall`, `TheArcFollowsGravityAndIsTheSameEveryRun`, `DragShortensTheFlight`, `AClientCopyKeepsTheServersIdAndEndsWhenTold`, `SubStepsAreCapped`, `KindsComeFromTheDataFileWithTheCreatureShotsFirst`, `SpellBoltRowsHaveTheBoltLook`, `ParseKindRejectsBadRows`, `TheBreakRollIsDeterministicAndNearItsChance`, `ReflectOffAFloorAndAWall`, `DensityNormalPointsOutOfTheSolid`, `PreviewPathStraightLine`, `PreviewPathDropsUnderGravity`, `PreviewPathStopsAtSolid`, `PreviewPathHonoursMaxPoints`, `PreviewPathRejectsBadInput`, `PreviewShotUnknownBodyIsEmpty`.
- **Creatures** (creatures.cpp, 16): `SayLines`, `ParseAndRejects`, `FactionTable`, `SensesLightAndNoise`, `ThornbackAsBefore`, `ChaseKeptToChaseRange`, `NightHunterFireAndDay`, `InfightingAndAlert`, `SpawnRegionAndGridLight`, `SpawnFitsAndDue`, `BlindHunterBySound`, `ThrowAimLands`, `EssenceDropsAreRareAndMagicOnly`, `LightSleeperAndShieldKeys`, `OozeKeysAndWetSites`, `SentinelKeys`.
- **Melee** (melee.cpp, 13): `LightTimingsFollowTheTable`, `HoldingThroughTheWindUpMakesAHeavy`, `TwoLightsChainButNotThree`, `CancelsAndHyperArmour`, `TooTiredToSwing`, `SweepFindsCapsulesInTheArcAndReach`, `WeaponClasses`, `AHeavierHeadSwingsSlower`, `SetGemsAddTheirEffects`, `AGemSetsInAFreeSocketOnly`, `TheServersHitEventCarriesHeavyAndFromBehind`, `ComposedDamageComesFromTheHead`, `SoftTurnClosesOnTheTarget`.
- **Damage** (damage.cpp, 7): `FormulaResistanceArmourAndFloor`, `StatusFromHit`, `BurnTicksAndWaterPutsItOut`, `ChillSlowsAndThreeStacksFreeze`, `BleedStacksToThree`, `PoisonIgnoresArmourAndHerbCures`, `ShockInterruptsForOneStep`.
- **Poise** (damage.cpp, 5): `BreaksStaggersAndTheNextHitDoesMore`, `NoStunlockRightAfterAStagger`, `ComesBackAfterARest`, `SmallCreaturesHyperArmourAndParry`, `PlayerArmourBreaksOnBites`.
- **Defense** (defense.cpp, 3): `Shields`, `ParryWindow`, `DoubleTap`.
- **ShotPredictor** (ranged.cpp, 3): `TheServersCopyOfOurShotIsMatchedOldestFirstAndItsEndEndsOurs`, `AnotherKindOrALateCopyIsNotOurs`, `AShotTheServerNeverSendsEndsAfterTheWaitAMatchedOneIsKept`.
- **Combat** (combat.cpp, 28): `DroppedPilesKeepIdsAndOwnersOverASave`, `GraveLoadKeepsOffHandAndOwnLines`, `AGraveOnTheMapSaysWhenItOpensToOthers`, `ArmourReducesAHit`, `SecondComponentIsSummedIntoDealt`, `ParryWindowWidensByDefenderLatencyCapped`, `BlockedTwoPartHitCostsWholeDamage`, `CritChanceRolls`, `CritScalesBothComponents`, `CritNoneAtZeroChance`, `CritIsDeterministic`, `CritPredictedNeverRolls`, `DefenceEvents`, `DefenceArmourPerks`, `DefenceBlockStep`, `ParryMissBlocks`, `ParryRepeatTap`, `ParryTowerBlockedOnly`, `DefenceMoveStep`, `KeystoneDrawbacks`, `KeystoneParryRefund`, `KeystoneBlockCost`, `KeystoneLightStaggerImmune`, `KeystoneAllResist`, `MobilityStats`, `RareArmourReducesAHit`, `ArmourAddsPoiseAndLoad`, `ArmourWearsOnHitsAndBreaks`.
- **HostMelee** (hostserver.cpp, 4): `TheHeldCopyIsTheOneTheClientSwung`, `NoRecordOrAnUnknownOneTakesTheFirstCopy`, `ARecordlessCopyIsNotTheRareOne`, `TheHitCooldownIsPerCreature`. For setting up a host melee hit in a unit test, see card lighting.recipe-combat-test-setup.
- **animals.cpp** (3): `AnimalLagCompensation.AHitCountsWhereTheAnimalWasWithinTheRewind`, `AnimalAim.StaysOnTheSameAnimalWhenAnEarlierOneGoes`, `AnimalProjectiles.SpearsAndDartsPierceStonesAreBlunt`.

**Gap:** `Combat_DamageFor`'s step order (dodge, parry, block) has no unit test; `combat/parry-dodge` covers it on the runner.

**In a spec:** name the suite and the new test; a data default changed in `CreatureSpec` or projectiles.txt usually needs `Creatures.ThornbackAsBefore` or `Projectiles.KindsComeFromTheDataFileWithTheCreatureShotsFirst` rerun.
