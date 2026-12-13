---
id: water.test-map-gpu-fluid-scenarios
title: Which fluid scenarios' checks need the GPU fluid step
kind: test-map
area: water
topics: [fluids, tests, scenarios, runner, gpu]
sources: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/water_height_surface.cpp, tests/scenarios/fluid_flow_meter.cpp, src/space/scenario.h:ScenarioDef::needsGpuFluid, src/space/scenario.cpp:GpuFluidFilterKeeps, ".github/workflows/selfhosted.yml", "#3537"]
paths: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/water_height_surface.cpp, tests/scenarios/fluid_flow_meter.cpp, src/space/scenario.h, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
Some fluid scenarios assert that the GPU fluid step ran. A job where fluid may fall back to the CPU path (`FLUID_CPU`, the runner's cpu job) must not select them.

- `fluid/column-records`: the GPU variant sets `needsGpuFluid` and checks `Fluid::GpuMode() == !cpu` plus the GPU tile count. The `-cpu` twin pushes env `FLUID_CPU=1` and checks the CPU path; it runs anywhere.
- `water/height-surface`: the surface variant sets `needsGpuFluid` and checks `Fluid::GpuMode() && Fluid::SurfaceDrawOn()`. The marched variant checks the switches are off and runs on either path.
- `fluid/flow-meter`: runs on both paths and is not flagged. The flow-along-trench check (0.6-1.4 m^3/s) always runs; the steady-brick checks run only `if (gpu)`, otherwise a note says "CPU mode: no steady bricks to check". Tagged water/planet/local, not fluid.

**Mechanism:** `ScenarioDef::needsGpuFluid` plus `RAYLIBGAME_SCENARIO_GPU_FLUID=skip` (`GpuFluidFilterKeeps` in `src/space/scenario.cpp`) drops flagged scenarios from a run; `selfhosted.yml` sets `skip` in the cpu job (#3537).

**Not:** do not add a GPU-only check to a scenario without setting `needsGpuFluid`; it would go red on the cpu job and look like a regression. Do not flag a scenario whose GPU checks are behind `if (gpu)`.
