---
id: space.test-map-scenarios
title: Scenarios that guard rockets, stations, Luna and the star
kind: test-map
area: space
topics: [scenarios, tests, rocket, station, star, runner]
sources: [tests/scenarios/rocket_frames.cpp, tests/scenarios/space_luna_walk.cpp, tests/scenarios/space_station_air.cpp, tests/scenarios/space_station_hatch.cpp, tests/scenarios/space_star_eclipse.cpp, tests/scenarios/space_star_year.cpp, tools/ci/nightly_scenarios.txt, tools/ci/scenario_owners.txt, "#2000", "#2751", "#1768"]
paths: [tests/scenarios/rocket_frames.cpp, tests/scenarios/space_luna_walk.cpp, tests/scenarios/space_station_air.cpp, tests/scenarios/space_station_hatch.cpp, tests/scenarios/space_star_eclipse.cpp, tests/scenarios/space_star_year.cpp, tools/ci/nightly_scenarios.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-s2
status: reviewed
---
Owner of `rocket/*` and `space/*`: Space (`tools/ci/scenario_owners.txt`). File-to-tag rules: `tools/ci/scenario_map.txt`.

**`tests/scenarios/rocket_frames.cpp`** (planet world; all fly the `--test-rocket` rocket: 1 engine, 4 legs, 4 tanks,
guidance, cockpit, 60 rocket_fuel, 1 oxygen_canister):
- `rocket/luna-landing`: from 3 km over Luna the Land autopilot touches down on Luna under 5 m/s with 0 damage.
- `rocket/orbit-closure`: 10 orbits at 45 km at warp level 6 (100x); drift under 600 m. About 147 s on the runner:
  listed in `nightly_scenarios.txt` (full tier only).
- `rocket/soi-trip`: a Luna flyby at warp level 2 (5x); enters and leaves Luna's sphere of influence; with frames on
  at least 2 frame switches, each with a jump under 0.001 m.
- `rocket/dock-warp`: at 100x warp beside a station, K docks (no second station) and U undocks where it docked.
- `rocket/station-hold`: a station 20 m away; the separation changes by less than 1 m in 30 s.
- `rocket/frame-save` (env `RAYLIBGAME_FRAMES=1`; tags frames, saves, local): after save and load the frame position
  and velocity match to 1e-6 and the orbit radius stays within 5 m over 10 s.
- `-pose` twins of orbit-closure, soi-trip and station-hold set `RAYLIBGAME_FRAMES=1` (tags pose, local). Body frames
  are on by default (`Frames_On`, `RAYLIBGAME_FRAMES=0` turns them off), so the untwinned names run with frames too.

**`space/*`:**
- `space/luna-walk` (tags space, physics, frames): gravity felt on Luna within 5% of its surface value; poured water
  over 0.4 m^3 and matching the ledger within 0.01 m^3. Listed in `nightly_scenarios.txt` as slow (full tier only).
- `space/station-air` (tags space, world): sealed room breathable; wall removed: vacuum; patched: a room again but
  no air.
- `space/station-hatch` (tags space, world): hatch shut: breathable; `Station_ToggleHatch` returns 1 and the room is
  vacuum; returns 0 on shutting.
- `space/star-year`, `space/star-eclipse` (tags space, star, world): see `space.star`.

**Art's views of space parts:** `visual/art-rocket`, `visual/art-rocket-flight` (local), `visual/art-station`,
`visual/art-station-doors`.

Frames-only checks: `water.test-map-frames-scenarios`. Every `rocket/*` scenario carries the tag `local` (`Common`
sets frames, local). The runner still runs them: its steps select `tag:frames` and `tag:pose` (selfhosted.yml);
`local` exempts a scenario from static check 5, keeps it off the hosted null-GL shards, and stops `tools/ci/ci_plan.sh`
running it by name just because its file changed.
