---
id: water.filemap-ipbf-bench-knobs
title: Where the IPBF particle bench knobs live
kind: filemap
area: water
topics: [water, ipbf, bench, s0, cost-knobs]
sources: [tests/scenarios/water_swe_bench_ipbf.cpp, src/engine/ipbf.h, src/engine/ipbf_solver.h, src/engine/ipbf_solver.cpp, src/space/scenario.cpp, src/engine/ipbf_lanes.h, src/engine/ipbf_lanes.cpp, src/engine/ipbf_solver_test.cpp, "#4210", tests/scenarios/water_contact_spots.cpp]
paths: [tests/scenarios/water_swe_bench_ipbf.cpp, src/engine/ipbf.h, src/engine/ipbf_solver.h, src/engine/ipbf_solver.cpp, src/space/scenario.cpp, src/engine/ipbf_lanes.h, src/engine/ipbf_lanes.cpp, src/engine/ipbf_solver_test.cpp, tests/scenarios/water_contact_spots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
Run: `--scenario water/swe-bench-ipbf` (tags water, bench, perf; `ScenarioWorld::Sandbox`, the solver runs on its own
boxes). That scenario and the solver sources read no env switch. `water/swe-bench-threads` (same file; `JobSystem(T)` for
1/2/4/8/12/16) reads `RAYLIBGAME_IPBF_SWEEP_SMALL` (set: 1 thread, small block). `ipbf_solver_test.cpp` reads its own
(`water.test-map-ipbf-unit-tests`). A per-scenario env belongs in `ScenarioDef::env`.

- Particle spacing and mass: `kSpacing`, `kMass` (`src/engine/ipbf.h`).
- Solver knobs: `SolverConfig` (`src/engine/ipbf_solver.h`). The scenario bench switches `Solver::setSearch` and
  `setCostKnobs(xsphMode, laneSum)`; `setSpeedKnobs` is used by the unit tests.
- Cost knobs (#4210): `search` (0-3; 3 keeps each neighbour's slot and spiky gradient coefficient, `KernelGradCoef`),
  `xsphMode` (0 grid walk; 1 last density walk's list; 2 folded into the last Gauss-Newton walk), `laneSum` (0
  sequential; 1 AVX2 8-lane; 2 scalar twin), `blendRate` (with `blendV0`/`blendV1`). Lane code:
  `src/engine/ipbf_lanes.h/.cpp`.
- Benched variants: `kVariants`, `struct Variant` (`tests/scenarios/water_swe_bench_ipbf.cpp`). Unit-test twin:
  `IpbfBench.Cost32k`.
- Cost-knob tests: `IpbfSolver.CostKnobsHashOneFourEight`, `IpbfSolver.RestingBoxAtRestCostKnobs`,
  `IpbfSceneE.CostKnobsDynamics`, `IpbfLanes.ListAndSumsMatchWalk`, `IpbfLanes.FixedReductionOrder`.
- Scenes: `Ipbf::SceneE`, `MakeBlob32k` (`ipbf_solver.h`), and a resting block the scenario fills itself.
- Threads: `JobSystem js(4)`, hardcoded in the scenario step.
- Timings: `Ipbf::StepProf` via `Solver::setProf`; `Report` / `ReportVariant` print the `[ipbfBench]` lines.

The S0 prototype (`src/engine/swe3d.*`) is not used by this bench.

`RAYLIBGAME_IPBF_TRIO` is read in `DefineIpbfE` (`water/swe-debug-e-ipbf`, `water_swe_debug_3d.cpp`) and in `MakeSolver`
(`water_contact_spots.cpp`, the `water/contact-*-ipbf` scenarios): `1` applies `Ipbf::ApplyDampingTrio`, `s` sets
`settleSteps = 30`, `0` sets `xsphMode = 0`, `laneSum = 0`, `blendRate = 0` (the pre-#4210 knobs); unset or any other
value leaves the defaults.
