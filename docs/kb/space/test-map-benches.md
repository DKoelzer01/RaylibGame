---
id: space.test-map-benches
title: "Space benches: --test-rocket, --test-station, --test-orbit, --test-moon"
kind: test-map
area: space
topics: [benches, regression, rocket, station, orbit, moon]
sources: [src/space/main.cpp, src/space/rocket_test.cpp:RocketTest_Update, src/space/rocket_test.cpp:StationTest_Update, tools/regression.sh, "#1709", "#1132", "docs/notes/testing.md"]
paths: [src/space/rocket_test.cpp, src/space/main.cpp, tools/regression.sh, tests/scenarios/space_orbit_bench.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
Old-style bench flags (new tests are scenarios, `space.test-map-scenarios`). In `tools/regression.sh` an `H` line runs
headless on the runner, an `L` line on this PC (machine slot). The `space` set is opt-in: `tools/regression.sh space`;
`tools/regression.sh planet` runs none of it except `--test-moon`.

- `--seed 42 --bench 3 --time-scale 8 --test-rocket`, also `--seed 9` (L; `RocketTest_Update`; "needs the planet").
  Ascent to 45 km; orbit =
  periapsis and apoapsis above the orbit threshold (`kRocketOrbitAltitude`, rocket.h, #3693) within 240 s; save and load in orbit (within 500 m); 8 s at warp level 6 keeps
  both within 1,500 m; deorbit and land within 300 s. Prints `bench: rocket gate (build, launch, orbit, land):
  PASS/FAIL`: orbited, 0 damage, 0 deaths, air used.
- `--seed 42 --bench 3 --time-scale 8 --test-station` (L; `StationTest_Update`): the rocket plus a `StationCore`, 75
  fuel; deploy, dock, give 400 kg, undock, dock again, take 200 kg back, save and load (periapsis within 500 m, fuel
  within 1 kg). Prints `bench: station: ... -> PASS/FAIL`. #1709 (--test-station: the station-core rocket reaches no
  orbit) is open, labelled "fixed in open PR"; not run here.
- `--bodies resources/data/bodies_asteroids.txt --bench 5 --test-orbit 10` (L): NOT a rocket test. The player is put
  1.35 radii from the first body at circular speed, no input; it prints "stable", "CRASHED into the surface" or
  "ESCAPED" (beyond 3 radii). No PASS/FAIL line. #1132 (--test-orbit crashes into the surface at once) is open.
  Gated headless twin: scenario `space/orbit-bench`.
- `--seed 42 --bench 5 --test-moon` (H, in the `planet` set): the player on the first moon; prints its position
  against the analytic orbit, standing drift and a jump, then digs 4 s: PASS when the upward speed stays under 3 m/s
  and the rise under 1.5 m.
- `--test-ring`: `space.test-map-ring-bench`.

docs/notes/testing.md: skip in a light round unless touched.
