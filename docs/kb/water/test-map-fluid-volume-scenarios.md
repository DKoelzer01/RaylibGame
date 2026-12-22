---
id: water.test-map-fluid-volume-scenarios
title: What the fluid volume and kernel scenarios check
kind: test-map
area: water
topics: [tests, scenarios, fluids, conservation]
sources: [tests/scenarios/fluid_dam_break.cpp, tests/scenarios/fluid_leak.cpp, tests/scenarios/fluid_mass_ledger.cpp, tests/scenarios/fluid_pour_dry.cpp, tests/scenarios/fluid_pour_pit.cpp, tests/scenarios/fluid_surface_probe.cpp, tools/ci/nightly_scenarios.txt]
paths: [tests/scenarios/fluid_dam_break.cpp, tests/scenarios/fluid_leak.cpp, tests/scenarios/fluid_mass_ledger.cpp, tests/scenarios/fluid_pour_dry.cpp, tests/scenarios/fluid_pour_pit.cpp, tests/scenarios/fluid_surface_probe.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: reviewed
---
All run in the sandbox with `--day`, tags `fluid`, `water`, on the null-GL shards and the runner
(`water.test-map-where-tests-run`).

- `fluid/dam-break` (nightly list): a 20 m reservoir, 4 m wide, behind a 2 m wall, filled
  2 m deep; the wall is cut. Asserts reservoir depth > 1.5 m, the front reached 10 m, its
  mean speed 0.4-1.3 of Ritter's 2 sqrt(g h0).
- `fluid/leak` (nightly list): the same reservoir, a 1 x 1 m hole 0.5 m over the floor.
  Depth before > 1.5 m; outflow at 1-3 s within 0.4-1.6 of sqrt(2 g head) m^3/s; depth after 60 s within 0.25 m of
  an orifice-weir model; on the grass < 0.05 m^3;
  past the wall before the hole < 0.2 m^3.
- `fluid/mass-ledger`, `-cpu` (same setup: the CPU kernel is the only one since #4907; nightly list), `-luna` (`RAYLIBGAME_FLUID_GSCALE=0.16650`), all with
  `RAYLIBGAME_FLUID_NOEVAP=1`: a closed 2 x 2 m pen; 1.9 m^3 poured over 2 s, 0.5 m^3 taken at 10 s,
  sampled to 40 s. Asserts every cube placed, ledger poured > 1.5 m^3, taken > 0.2 m^3, > 40 samples,
  and the drift of `Fluid::GetStats().volume` from `Fluid::GetLedger` < 0.5% of the poured.
- `fluid/pour-dry` (timeout 780 s): 0.5 m^3 on flat ground, in fluid time. Poured > 0.45 m^3; share
  held > 0.9 at 10 s, > 0.5 at 60 s, < 0.7 at 5 min, < 0.3 at 8 min; held volume < ledger net + 0.01 m^3.
- `fluid/pour-pit`: 3 m^3 poured into a carved 2.2 m ball. After 20 s: > 2.5 m^3 in the pit, > 2.5 m^3 within
  5 m, < 0.1 m^3 on the rim ring.
- `fluid/surface-probe`: a 2 x 2 m pit 3 m deep under a steady pour. More than 50 frames
  probed; 0 frames where `Fluid::SurfaceAbove` reads more than 0.2 m under the top wet cell.
