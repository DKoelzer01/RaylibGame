---
id: water.filemap-ipbf-bench-knobs
title: Where the IPBF particle bench knobs live
kind: filemap
area: water
topics: [water, ipbf, bench, s0, cost-knobs]
sources: [tests/scenarios/water_swe_bench_ipbf.cpp, src/engine/ipbf.h, src/engine/ipbf_solver.h, src/engine/ipbf_solver.cpp, src/space/scenario.cpp, src/engine/ipbf_lanes.h, src/engine/ipbf_lanes.cpp, src/engine/ipbf_solver_test.cpp, "#4210"]
paths: [tests/scenarios/water_swe_bench_ipbf.cpp, src/engine/ipbf.h, src/engine/ipbf_solver.h, src/engine/ipbf_solver.cpp, src/space/scenario.cpp, src/engine/ipbf_lanes.h, src/engine/ipbf_lanes.cpp, src/engine/ipbf_solver_test.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 0f39cae2 kb-ipbf-knobs-update-4210
status: draft
---
Run: `--scenario water/swe-bench-ipbf` (Scenario_PrepareArgs, scenario.cpp); tags water, perf; headless
ScenarioWorld::Sandbox. The scenario and every src/engine/ipbf* file read no env switch (no getenv/EnvFlag in
them). A per-scenario env belongs in ScenarioDef::env (scenario.h); precedent:
tests/scenarios/water_swe_bench.cpp sets RAYLIBGAME_EROSION there. Harness-wide scenario env is read in
src/space/scenario.cpp (RAYLIBGAME_SCENARIO_SKIP_FILE, RAYLIBGAME_PROFILE, RAYLIBGAME_SCENARIO_SEED,
RAYLIBGAME_TIMING_GATES).

Knobs, and where each is read:
- Particle spacing and mass: kSpacing, kMass (src/engine/ipbf.h).
- Solver knobs (neighbour search, skin, cache, reorder, wall model, sleep/settle): SolverConfig
  (src/engine/ipbf_solver.h); the bench switches them through Ipbf::Solver::setSearch and setSpeedKnobs
  and setCostKnobs(int xsphMode, int laneSum) (ipbf_solver.h).
- Cost knobs (#4210), all in SolverConfig (src/engine/ipbf_solver.h): search (modes 0-3; 3 keeps each neighbour's
  slot and its spiky gradient coefficient, KernelGradCoef in src/engine/ipbf.h), xsphMode (0: grid walk; 1: the
  last density walk's list at the final positions; 2: folded into the last Gauss-Newton walk), laneSum (0:
  sequential sums; 1: AVX2 8-lane; 2: the scalar twin) and blendRate (the pass k blend rate; blendV0/blendV1
  beside it). Lane code: src/engine/ipbf_lanes.h/.cpp - LaneSums, DensityLanesAvx2 (AVX2), DensityLanesScalar
  (bit-equal twin), LanesAvx2Supported().
- The benched variants: kVariants and struct Variant (tests/scenarios/water_swe_bench_ipbf.cpp); each variant
  also carries the cost knobs (xsph, lanes). The unit-test twin is TEST(IpbfBench, Cost32k) in
  src/engine/ipbf_solver_test.cpp.
- Pinned-hash and cost tests (src/engine/ipbf_solver_test.cpp): TEST(IpbfSolver, CostKnobsHashOneFourEight)
  (thread independence, AVX2 == the twin, own hashes), TEST(IpbfSolver, RestingBoxAtRestCostKnobs),
  TEST(IpbfSceneE, CostKnobsDynamics), TEST(IpbfLanes, ListAndSumsMatchWalk), TEST(IpbfLanes, FixedReductionOrder).
- Scenes: Ipbf::SceneE and MakeBlob32k (ipbf_solver.h; built in ipbf_solver.cpp), plus a resting block the
  scenario fills on the kSpacing lattice.
- Thread count: the JobSystem the scenario step builds (hardcoded there).
- Per-phase timings: Ipbf::StepProf (ipbf_solver.h), attached with Solver::setProf; Report and ReportVariant in
  the scenario print the [ipbfBench] lines.

The S0 3D momentum-cell prototype (src/engine/swe3d.*) is the comparison target of #4210 but is not linked into
this bench; its SWE_SCENE_DEBUG switch is read only in swe3d.cpp and swe_scenes.cpp unit-test paths.

The trio switch RAYLIBGAME_IPBF_TRIO is read in DefineIpbfE (scenario water/swe-debug-e-ipbf) in
tests/scenarios/water_swe_debug_3d.cpp: '1' applies Ipbf::ApplyDampingTrio (src/engine/ipbf_solver.h), 's' sets
settleSteps (settled water only), 0 or unset leaves the defaults.
