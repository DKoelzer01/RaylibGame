---
id: space.overview
title: "Space on one page: rockets, stations, bodies, the ring, the star"
kind: overview
area: space
topics: [rocket, station, bodies, ring, star, plan13]
sources: [src/space/rocket.h, src/space/station.h, src/engine/bodies.h, src/engine/world.cpp:generateWorld, src/engine/world.cpp:advanceBodies, src/engine/ring.h, src/engine/starmath.h, src/space/main.cpp, "#1262"]
paths: [src/space/rocket.cpp, src/space/station.cpp, src/engine/bodies.cpp, src/engine/world.cpp, src/engine/ring.cpp, src/engine/starmath.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 fact-check
status: reviewed
---
Space is Plan 13 (#1262, tiers 8-15). On staging it has six parts.

**1. The system definition** (`src/engine/bodies.h/.cpp`): `resources/data/bodies.txt` is parsed into `BodyDef`s
(`LoadSystemDef`). Planets and moons take radius, gravity, air and terrain style from a world file,
`resources/data/worlds/<name>.txt` (`src/engine/worldprofile.h`). See `space.bodies-data`.

**2. World generation and orbits** (`src/engine/world.cpp`): `generateWorld` turns the definitions into `Planetoid`
objects; `advanceBodies` moves them every step on analytic circular orbits read from the world clock. Gravity is
`BodyGravityAt` / `GravityAt`. See `space.system-generation`.

**3. The ring** (`src/engine/ring.h/.cpp`): 60,000 instanced rocks 50 km above Terra; a rock near the player is
promoted to a real voxel body and demoted again. See `space.ring-system`.

**4. The star** (`src/engine/starmath.h/.cpp`): not a `Planetoid`. It drives the sun direction and eclipses, only with
`RAYLIBGAME_STAR=1`. See `space.star`, `space.switch-star`.

**5. The rocket** (`src/space/rocket.h/.cpp`): a build plot with a cockpit. States `RocketState::None / OnPad /
Flying`. In flight the plot rides a "vehicle" `Planetoid` and is integrated in substeps of at most 1/120 s. One
rocket per game process (file-level state). See `space.rocket-flight`, `space.rocket-stats`, `space.rocket-autopilot`,
`space.rocket-touchdown`, `space.rocket-warp`, `space.rocket-orbit-map`. Part numbers are data: `resources/data/ship_parts.txt`.

**6. Stations** (`src/space/station.h/.cpp`, `stationvolumes.h`, `dockaid.h`): a `StationCore` deployed in orbit
founds a body named "station" on exact Kepler elements; rockets dock and trade fuel; sealed rooms hold air; Hatch and
Airlock parts are doors. See `space.stations`, `space.station-air`.

**Entry points per sim step** (`src/space/main.cpp`, in this order): `advanceBodies(world, dt x Rocket_Warp())`, then
`Station_Update(world)` (only while a world is running, `simState == 1`), then `Rocket_Update(world, input, dt x
Rocket_Warp())` aboard or `Rocket_Update(world, input, dt)` on foot (not called at all while piloting a ship, `ship.piloted`); per frame `Rocket_View` (chase
camera, interpolation) and `Rocket_DrawHUD`. Saves: `Rocket_Save` then `Station_Save` from `GameSave_Register`
(`space.contract-saves`).

**Two flight paths.** By default (body frames on) the rocket's state lives in a Plan 11 body frame
(`Frames_Acceleration`, `Frames_Choose`). With `RAYLIBGAME_FRAMES=0` it flies in world coordinates against `GravityAt`.
Frames belong to Water: read `water.body-frames` and `water.switch-frames`; this area's side is `space.contract-frames`.

**Tests:** scenarios `rocket/*` and `space/*` (owner Space in `tools/ci/scenario_owners.txt`), unit tests in the same
.cpp files, and the benches `--test-rocket`, `--test-station`, `--test-ring`, `--test-orbit`, `--test-moon`. See
`space.test-map-scenarios`, `space.test-map-unit`, `space.test-map-benches`, `space.test-map-ring-bench`.

**What is not there yet:** rocket flight and stations are not networked (`space.contract-multiplayer`); `bodies.txt`
has no planet or moon besides Terra and Luna; Terra does not orbit the star (stage 1 moves the star). Open issues:
`space.state`.

Do not: add a second rocket by copying state (the file-level state assumes one); reorder `bodies.txt` lines
(`space.invariant-bodies-file-order`); insert a `PartType` in the middle
(`space.invariant-append-only-kinds`; how to add one: `space.recipe-add-part-type`).
