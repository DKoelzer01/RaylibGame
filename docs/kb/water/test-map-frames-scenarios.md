---
id: water.test-map-frames-scenarios
title: What the frames/* scenarios check
kind: test-map
area: water
topics: [tests, scenarios, frames, plan11, player]
sources: [tests/scenarios/frames_still.cpp, tests/scenarios/frames_ride.cpp, tests/scenarios/frames_build_hold.cpp, tests/scenarios/frames_long_fall.cpp, tests/scenarios/frames_fly_cross.cpp, tests/scenarios/frames_net_correction.cpp, tools/ci/nightly_scenarios.txt, tools/ci/known_failures.txt, .github/workflows/selfhosted.yml]
paths: [tests/scenarios/frames_still.cpp, tests/scenarios/frames_ride.cpp, tests/scenarios/frames_build_hold.cpp, tests/scenarios/frames_long_fall.cpp, tests/scenarios/frames_fly_cross.cpp, tests/scenarios/frames_net_correction.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 031bbbcc kb-factcheck-water5-3893
status: reviewed
---
All are planet-world scenarios (self-hosted runner only: the hosted null-GL shards run sandbox scenarios), selected by `tag:frames`. "Nightly list" (tools/ci/nightly_scenarios.txt): tag selections
run them in the full tier only. Since F8a (#2114) frames are on by default, so the
base scenarios run the frames path too; each `-pose` twin still sets `RAYLIBGAME_FRAMES=1` explicitly and replaces
the tags with `pose` alone; CI's `tag:pose` step runs them only in the full tier, on the Thursday schedule or with `pose=1`.

- `frames/still` (tags `frames`, `physics`, `planet`; nightly list): stands 180 s at the start and on the
  equator. Asserts feet drift < 0.05 m, view turn < 0.5 deg, still grounded; with `Frames_On()` also a Fixed frame
  on the body underfoot and frame speed < 0.01 m/s. `frames/still-pose` adds largest single step < 0.001 m.
- `frames/ride`, `-pose` (tags `frames`, `physics`; `--bodies resources/data/bodies_asteroids.txt`; `realTime`):
  the first body set spinning 10 deg/s; standing 3 s: view drift < 0.5 deg, feet drift < 0.05 m.
- `frames/build-hold`, `-pose` (tags `frames`, `build`): the build tool held still 10 s. Asserts the tool aimed,
  0 plot or cell flips, a new plot's origin moving < 1.01 float grains on an axis. `-pose` is listed in tools/ci/known_failures.txt (#3763, flaky).
- `frames/long-fall`, `-pose` (tags `frames`, `physics`, `planet`): drops of 100 m and 1 km at the start and on
  the equator. Per drop: 0 placements during it, no death before touchdown, fall speed within 5% + 0.2 m/s of
  free fall, eastward drift within 25% + 0.03 m of the Coriolis drift. Nightly list.
- `frames/fly-cross`, `-pose` (tags `frames`, `camera`): the fly camera following the moon goes from 2.6 to 1.4
  moon radii and back at 0.2 radii/s. Asserts 2+ crossings of the 2-radius line and worst step beyond the
  nudge < 0.05 m.
- `frames/net-correction` (always `RAYLIBGAME_FRAMES=1`; nightly list): 1 s into a fall from 60 m, the net state
  gets 5 m/s more up and is applied. Asserts on the frame path, upward change
  4.9-5.1 m/s, sideways change < 0.1 m/s, and a frame later the upward change within 0.3 m/s of 5 - 9.8 t.
