---
id: space.state
title: Where Space stands (2026-12-22)
kind: state
area: space
topics: [state, plan13, open-issues]
sources: [src/space/rocket.cpp, src/space/station.cpp, src/engine/plots.h, src/space/stationvolumes.h, resources/data/bodies.txt, resources/data/worlds/luna.txt, tools/ci/nightly_scenarios.txt, "#1262", "#1273", "#1275", "#1276", "#1278", "#1279", "#1132", "#336", "#2358"]
paths: [src/space/station.cpp, src/engine/plots.h, src/space/stationvolumes.h, resources/data/bodies.txt, resources/data/worlds/luna.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 24aa82a6 fact-check
status: reviewed
---
Dated 2026-12-22, staging 24aa82a6. Issue states read that day.

**In staging (code checked):** world files per planet and moon; Luna; the 60,000-rock ring; rockets with autopilot,
heat, damage, time warp and saves in flight; stations on Kepler orbits with deploy, dock, fuel transfer and the dock
aid; room-based station air; Hatch and Airlock parts; the star, stage 1, behind `RAYLIBGAME_STAR`; an autopilot
landing on Luna (`rocket/luna-landing`); `regolith` and `helium3` in Luna's world file; a planned-burn and transfer
display on the orbit map; a Belt ring and Belt asteroids in bodies.txt.

**Open issues:**
- #1262 (Plan 13: Space) is the tracking issue.
- #1273 (the star as a body): the drawn disc size from radius and distance, and Terra on a real orbit (waits for
  body frames, #667).
- #1275 (stations v2): a breach still vents a room at once (the leak model in stationair.h is unused); station
  habitat, storage, power and docking-port parts are data only; no station thruster.
- #1276 (Luna as a destination), #1278 (per-body erosion bake and region saves), #1279 (the Belt and the manoeuvre
  planner).
- #1280 (Tempest), #1281 (Ashfall), #1282 (Glacies and Cinder), #1283 (the Vigil), #1284 (the fold drive).
- #1132 (`--test-orbit` crashes into the surface at once).
- #336 and #2358: multiplayer work for vehicles, rockets and stations.

**Values marked GUESS in the source:** the star's radius and distance (bodies.txt), `StationAir::kLeak`, the hatch
and station module recipe costs.
