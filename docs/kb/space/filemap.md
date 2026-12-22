---
id: space.filemap
title: Which files hold the space code, data and tests
kind: filemap
area: space
topics: [files, rocket, station, bodies, ring, star, tests]
sources: [src/space/rocket.h, src/space/station.h, src/space/stationvolumes.h, src/space/stationair.h, src/space/dockaid.h, src/engine/bodies.h, src/engine/worldprofile.h, src/engine/ring.h, src/engine/starmath.h, tests/scenarios/rocket_frames.cpp, tools/ci/scenario_owners.txt]
paths: [src/space/rocket.cpp, src/space/station.cpp, src/engine/bodies.cpp, src/engine/ring.cpp, src/engine/starmath.cpp, tests/scenarios/rocket_frames.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g2
status: reviewed
---
**Game side (`src/space/`)**
- `rocket.h/.cpp`: the rocket: stats, launch, flight, autopilot, landing, heat, HUD, orbit map (`DrawOrbitMap`), deploy/dock/undock,
  saves; unit tests `RocketLaunch.*`, `RocketReset.*` and other `Rocket...` suites.
- `station.h/.cpp`: station bodies on Kepler orbits, `Station_Pressurised`, saves; unit tests `StationAir.*`,
  `DockAid.*`.
- `stationvolumes.h/.cpp`: `Station_FindRooms`, `PartPassesAir`, `Station_CarryPressure`; unit tests `StationRooms.*`.
- `stationair.h`: the `StationAir` module model (tested, not used by the game).
- `dockaid.h`: `ComputeDockAid`, `DockWithinTolerance` (header only).
- `buildtool.h/.cpp`: `Station_ToggleHatch`, `kAirlockInterlock`; unit tests `DungeonEdits.Hatch...`, `.Airlock...`.
- `rocket_test.h/.cpp`: benches `--test-rocket` (`RocketTest_Update`) and `--test-station` (`StationTest_Update`).
- `ring_test.cpp`: bench `--test-ring` (`RingTest_Update`). `machineact.h`: `kMachineActToggleHatch`.
- `survival.cpp`: life support aboard and in station rooms. `gamesave.cpp`: calls the save and load hooks.
- `main.cpp`: the call order per step, the bench flags, `--bodies`.

**Engine side (`src/engine/`)**
- `bodies.h/.cpp`: `BodyKind`, `BodyDef`, `ParseBodyDef`, `LoadSystemDef`; unit tests `Bodies.*`.
- `worldprofile.h/.cpp`: world files; unit tests `WorldProfile.*`.
- `world.cpp`: `generateWorld`, `advanceBodies`, `PlaceBodyOnOrbit`, `BodyGravityAt`, `GravityAt`, `Rings`.
- `worldtypes.h`: `Planetoid`. `plots.h`: `PartType`, `IsRocketPart`, `IsHatchType`. `netid.h`: `NetKind`.
- `ring.h/.cpp`: `RingSystem`. `starmath.h/.cpp`: the star; unit tests `StarMath.*`.
- `frames.h/.cpp`: body frames (Water's, `water.body-frames`).

**Data (`resources/data/`)**: `bodies.txt`, `bodies_asteroids.txt`, `worlds/terra.txt`, `worlds/luna.txt`,
`ship_parts.txt`; rocket items and recipes in `items.txt`, `recipes.txt`, `research.txt`, `tiers.txt` (Progression's
files).

**Scenarios (`tests/scenarios/`)**: `rocket_frames.cpp` (all `rocket/*`, and `space/luna-lander`), `space_luna_walk.cpp`,
`space_luna_ores.cpp`, `space_orbit_bench.cpp`,
`space_station_air.cpp`, `space_station_hatch.cpp`, `space_star_eclipse.cpp`, `space_star_year.cpp`;
`visual_art_rocket.cpp`, `visual_art_rocket_flight.cpp`, `visual_art_station.cpp`, `visual_art_station_doors.cpp`
(Art's views of this area's parts).

**CI lists:** `tools/ci/scenario_owners.txt` (`^(rocket|space)/ | Space`), `tools/ci/scenario_map.txt` (a change to
`rocket*`, `orbit*`, `world`, `frames` runs `tag:frames,tag:world`; `station`, `telescope`, `suit*` run `tag:frames,tag:craft`; `resources/data/ship_parts.txt` runs `space/luna-lander,tag:world`), `tools/ci/nightly_scenarios.txt`.
`docs/queues/space.txt` is the retired queue (2026-12-08); what is next is in `docs/project/roadmap.md`.
