---
id: water.test-map
title: Which tests guard water and body frames
kind: test-map
area: water
topics: [tests, scenarios, parity, runner]
sources: [tests/scenarios, tools/ci/scenario_map.txt, tools/ci/scenario_owners.txt, src/space/scenario.cpp:Scenario_PrepareArgs, src/space/scenario.cpp:Matching, src/space/scenario.cpp:RunParity, src/space/scenario.h:ScenarioDef, src/space/main.cpp:main, src/engine/fluidkernel.cpp, src/engine/fluid.cpp, src/engine/waterfield.cpp, src/engine/frames.cpp, src/engine/world.cpp, src/space/watercaves.cpp]
paths: [tests/scenarios, tools/ci/scenario_map.txt, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Scenarios named `fluid/`, `water/` and `frames/` belong to Water (`tools/ci/scenario_owners.txt`); `perf/` is Tools'.
Run one with `game.exe --scenario NAME`, a group with `--scenario tag:fluid` (comma-joined names and tags work).
Defaults: lockstep fluids, a fixed 1/60 s frame, seed 42. A scenario's `s.env` or `s.seed` overrides them:
`fluid/flow-meter` and `fluid/pond` turn lockstep off, `water/river-bank-dig-playtest` has its own seed.

What each scenario asserts: `water.test-map-fluid-volume-scenarios`, `water.test-map-fluid-pressure-take-scenarios`,
`water.test-map-fluid-kinds-scenarios`, `water.test-map-fluid-planet-scenarios`, `water.test-map-water-scenarios`,
`water.test-map-frames-scenarios`. Where each runs and the known failures: `water.test-map-where-tests-run`.

| part | unit tests (game_tests) |
|---|---|
| kernel, volume | `FluidKernel.DamBreakConservesWaterExactly`, `.IsDeterministic`, `.CellsNeverOverfill`, `.DammedWaterStaysBehindTheDam`, `.FlowScalesWithBodyGravity` |
| kinds | `FluidKernel.ViscousKindKeepsItsVolumeUnderColumnFlow` |
| clock, keys | `Fluid.TicksDueKeepsRealTimeWhenFramesAreLongerThanATick`, `Fluid.CellKeysStayApartPastTheBrickKeysRange` |
| drawing | `WaterField.*` (4 tests) |
| rivers, sound | `WaterCaves.RiversByTheirFlowAndADivertedRiverIsQuiet`, `.FlowLoudnessAndDrips` |
| frames | `FramesCore.*` (5 tests, `frames.cpp`), `Frames.*` (`world.cpp`) |

**What a path change triggers** (`tools/ci/scenario_map.txt`): `src/engine/` fluid, fluidkernel, waterfield,
watersurface, watercaves -> `tag:fluid`, `fluid/flow`, `fluid/dam-break`; `src/space/` watercaves, waterfalls,
waterworks, weather -> `tag:fluid`, `tag:world`; `resources/data/fluids*` and fluid/water shaders -> `tag:fluid`;
terrain and world generation sources -> `tag:fluid` too; player, frames, bodyframes, physics, world -> `tag:frames`,
`tag:world`.

**Must stay exact:** `FluidKernel.DamBreakConservesWaterExactly` and `.IsDeterministic`; Terra's
`Fluid::GravityScale` is exactly 1 (`fluid/luna-pour`). **CPU against GPU:** `--scenario-parity NAME [TICKS]`
(default 400 ticks) runs one lockstep scenario on the GPU, then with `FLUID_CPU=1`, and compares a per-tick hash of
every brick's cells; it is not exact today (#968 (CPU and GPU diverge on a released reach), informational).

**Measuring CPU fluid cost:** the headless runner has no compute shaders, so the CPU kernel is the default there. Explicit CPU twins: `fluid/dam-break-cpu`, `fluid/u-bend-cpu`, `fluid/mass-ledger-cpu` (each sets `FLUID_CPU=1`); the trench-drain analog is `fluid/flow-meter`; there is no canal or lake-spill scenario - the lake analog is the bench `--bench-fluid-cpu-lake`, and the multi-brick CPU bench is `--bench-fluid-cpu` (`RunCpuBench`, args TICKS REPEATS BRICKS). With `gTickTiming` the benches print per-section ms (`kSecNames`: list, pack, begin, substeps, unpack, post, flush) and, with `SetPassTiming(true)`, per-pass ms. Unit rigs: the `FluidStateHash` and `FluidCpuBench` tests in the fluid.cpp unit-test block.

Older `--test-*` benches in `src/space/main.cpp` (`--test-dam`, `--test-flow`, `--test-water`, `--test-ride`...) still
exist; new tests are scenarios.
