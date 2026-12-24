---
id: water.test-map-water-scenarios
title: What the water/* scenarios check (rivers, digs, shore, drawing)
kind: test-map
area: water
topics: [tests, scenarios, rivers, digs, shore, water-mesh]
sources: [tests/scenarios/water_river_bank_dig.cpp, tests/scenarios/water_river_trench.cpp, tests/scenarios/water_river_dry.cpp, tests/scenarios/water_river_on_ground.cpp, tests/scenarios/water_shore_dig.cpp, tests/scenarios/water_beach.cpp, tests/scenarios/water_diagonal_corner.cpp, tests/scenarios/water_film_on_tiles.cpp, tools/ci/nogl_exclude.txt, tools/ci/known_failures.txt]
paths: [tests/scenarios/water_river_bank_dig.cpp, tests/scenarios/water_river_trench.cpp, tests/scenarios/water_river_dry.cpp, tests/scenarios/water_river_on_ground.cpp, tests/scenarios/water_shore_dig.cpp, tests/scenarios/water_beach.cpp, tests/scenarios/water_diagonal_corner.cpp, tests/scenarios/water_film_on_tiles.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w1
status: reviewed
---
Tag `local` means run by name only (`water.test-map-where-tests-run`).

Only the scenarios below; other `tests/scenarios/water_*.cpp` are not covered here.

Planet scenarios:
- `water/river-bank-dig` (tags `water`, `local`): at the nearest river 1.5 m deep or more, a hole
  1.5 m beyond the water's edge, dug to 1.5 m under the river's level. After 20 s the hole's bottom must not be
  `Fluid::Wet`. `water/river-bank-dig-playtest`: the same at seed 2233234013 with
  `RAYLIBGAME_BANKDIG_AT="38.699 94.870"`.
- `water/river-trench` (tags `water`, `local`): a 15 m dead-end trench off that river, 40 s. Metrics only (fluid step, ms);
  checks only "dug the trench".
- `water/river-dry` (tags `water`, `terrain`, `local`): samples river points every 10 m within 2 km. Checks
  only that river points exist. `RAYLIBGAME_RIVER_PROBE="lat lon"` adds notes.
- `water/river-on-ground` (tags `world`, `water`, `terrain`): field queries within 6 km. Asserts river bed more
  than 3 m over the ground at < 0.5% of points and falls hanging or on a ledge < 0.1 of the falls (GUESS budgets);
  it also checks that sampled river points exist near the start. There is no box-notch check. Planet-wide fall
  metrics are notes only (#2525). Runs on the runner by `tag:world`.
- `water/shore-dig` (tags `water`, `visual`): three pits 0.5, 3 and 6 m inland of the waterline. Checks only a
  shore within 4 km. `SHOREDBG` adds cell notes.
- `water/beach` (tags `water`, `light`): a shore view for a person; the same check.

Sandbox scenarios (tags `fluid`, `water`, `build`; `--day`):
- `water/diagonal-corner` (`needsRender`): a walled 2 x 2 m pen whose inner walls meet only diagonally, filled for
  4 s. Asserts > 10 checks, pen triangles drawn > 0, 0 simulated samples wet outside the corner, 0 water-mesh
  triangles past the corner (counted only once the pen's wet-sample count has settled; also asserts that gate opened).
  Null-GL shards and the runner; no known-failure line (#1773 is closed).
- `water/film-on-tiles`: a 4 x 4 m pad of cubes under an 8 s pour. Asserts > 20 samples inside the film, 0 of them
  drawn less than 5 mm over the tiles' top. In `nogl_exclude.txt`: runner only.
