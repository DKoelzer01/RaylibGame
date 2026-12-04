---
id: space.test-map-unit
title: Unit tests in the space code (GoogleTest suites)
kind: test-map
area: space
topics: [tests, unit, rocket, station, bodies, star]
sources: [src/space/rocket.cpp, src/space/station.cpp, src/space/stationvolumes.cpp, src/space/buildtool.cpp, src/engine/bodies.cpp, src/engine/starmath.cpp, src/engine/worldprofile.cpp]
paths: [src/space/rocket.cpp, src/space/station.cpp, src/space/stationvolumes.cpp, src/space/buildtool.cpp, src/engine/bodies.cpp, src/engine/starmath.cpp, src/engine/worldprofile.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
Unit tests sit at the bottom of the .cpp they test, under `RAYLIBGAME_UNIT_TESTS`; hosted CI runs them on every PR
(`game_tests`). Suites of this area:

- **`RocketLaunch.OnlyOneLaunchDecisionPerStep`** (rocket.cpp): `LaunchWanted` gives one answer for pad and flight
  code. **`RocketReset.ClearsPerFlightState`**: `Rocket_Reset` clears warp, temperature,
  peak temperature, overheat, map view, flightTime, landings, damage and lastTouchdown (it does not assert throttle
  or autopilot).
- **`StationRooms.*`** (stationvolumes.cpp, 11 tests): `ClosedShellHoldsOneRoom`, `ARemovedWallCellVentsTheRoom`,
  `ADestroyedWallStopsHoldingAir`, `AWallBetweenMakesTwoRooms`, `ASolidBlockAndAnEmptyPlotHaveNoRooms`,
  `FirstScanStartsAtOneAtmosphere`, `AVentedRoomSealedAgainStartsEmpty`, `ANewWallKeepsTheAirOnBothSides`,
  `ASolidGateHoldsAirAPlainOneLeaks`, `AShutHatchHoldsAirAnOpenOneLeaks`, `AWireThroughAWallLeaks`.
- **`StationAir.*`** (station.cpp, 5 tests): the unused module model (`space.gotcha-stationair-unwired`).
- **`DockAid.*`** (station.cpp, 6 tests): `HeadOnApproach`, `Miss`, `MovingApart`, `NotMoving`, `Misaligned`,
  `Tolerance`.
- **`DungeonEdits.HatchTogglesOpenAndShutAndTheClientFollows`**, **`DungeonEdits.AirlockDoorsAreInterlocked`**
  (buildtool.cpp): `Station_ToggleHatch` and its part edits replayed on a client.
- **`Bodies.StarKindParsesAndRoundTrips`**, **`Bodies.LuminosityOnlyOnStars`** (bodies.cpp).
- **`WorldProfile.*`** (worldprofile.cpp): `DefaultsAreTodaysPlanetAndMoon`, `TerraAndLunaFilesMatchTheirDefaults`,
  `ParseLineAcceptsAndRejects`, `BodiesFileResolvesToTheOldDefinitions`, `BodyDefGravityAutoRoundTrips`,
  `RejectedLinesKeepTheEarlierValue` (and two more).
- **`StarMath.*`** (starmath.cpp, 10 tests), among them `SunDirectionTurnsThroughTheYear`,
  `TerraYearClosesAndMatchesGM`, `OrbitFollowsTheBodiesConvention`, `LightPointsAtTheStar`, `DiscCover`,
  `VisibilityEclipse`, and four `VisibilityMany...` cases.

What they pin: `WorldProfile.TerraAndLunaFilesMatchTheirDefaults` fails when `worlds/terra.txt` or `luna.txt`
changes without the default in code; `WorldProfile.BodiesFileResolvesToTheOldDefinitions` fails when bodies.txt no
longer resolves to the old radii and gravities.

No unit test covers `FlightStep`, the autopilot or `RingSystem`: those are guarded by scenarios and benches only.
world.cpp also holds `Frames.*` tests (Water's).
