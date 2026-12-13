---
id: water.test-map-gpu-fluid-scenarios
title: Which fluid scenarios' checks need the GPU fluid step
kind: test-map
area: water
topics: [fluids, tests, scenarios, runner, gpu]
sources: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/water_height_surface.cpp, tests/scenarios/fluid_flow_meter.cpp, src/space/scenario.h:ScenarioDef::needsGpuFluid, src/space/scenario.cpp:GpuFluidFilterKeeps, ".github/workflows/selfhosted.yml", "#3537", "tools/ci/nogl_exclude.txt", "src/platform/rcore_headless.c", "#4041"]
paths: [tests/scenarios/fluid_column_records.cpp, tests/scenarios/water_height_surface.cpp, tests/scenarios/fluid_flow_meter.cpp, src/space/scenario.h, src/space/scenario.cpp, "tools/ci/nogl_exclude.txt", "src/platform/rcore_headless.c"]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
Some fluid scenarios assert that the GPU fluid step ran. A job where fluid may fall back to the CPU path (`FLUID_CPU`, the runner's cpu job) must not select them.

- `fluid/column-records`: the GPU variant sets `needsGpuFluid` and checks `Fluid::GpuMode() == !cpu` plus the GPU tile count. The `-cpu` twin pushes env `FLUID_CPU=1`: every tile uploaded from the C++ rule, so it checks the upload path. It does **not** run anywhere: `tools/ci/nogl_exclude.txt` lists both names (hosted null-GL shards skip them: no buffer without compute, #3450); its header says the self-hosted workflow still runs them, and the cpu job's tag selection does not exclude them.
- `water/height-surface`: the surface variant sets `needsGpuFluid` and checks `Fluid::GpuMode() && Fluid::SurfaceDrawOn()`. The marched variant checks the switches are off and runs on either path.
- `fluid/flow-meter`: runs on both paths and is not flagged. The flow-along-trench check (0.6-1.4 m^3/s) always runs; the steady-brick checks run only `if (gpu)`, otherwise a note says "CPU mode: no steady bricks to check". Tagged water/planet/local, not fluid.

**Mechanism:** `ScenarioDef::needsGpuFluid` plus `RAYLIBGAME_SCENARIO_GPU_FLUID=skip` (`GpuFluidFilterKeeps` in `src/space/scenario.cpp`) drops flagged scenarios from a run; `selfhosted.yml` sets `skip` in the cpu job (#3537). The `skip` gate (comment: tag and `all` selections) drops only scenarios flagged `needsGpuFluid`; the `-cpu` twin is not flagged, so it runs on the cpu job too.

**A quick all-zero FAIL here is no compute, not a race (#4041).** When `Fluid::GetTileStats` reports `onGpu` false with every tile counter 0 while the `GpuMode`, pit, mismatches and refused checks pass, the machine had no GL context with compute (the failing runs were the cpu job on the PC runner, whose "GL context for the scenarios" step errors "No GL context (null GL)" yet lets the later steps run; the 10 checks fail exactly where a buffer is needed: the tile buffer exists, ticks compared (two checks), tiles compared, tiles uploaded, simple columns; the pit, `GpuMode`, mismatches and refused checks pass): `InitEGLContext` (`src/platform/rcore_headless.c`) failed (`RAYLIBGAME_NO_GL=1`, no EGL library, no device), so `Compute_Available()` is false, `TilesSync` (`src/engine/fluid.cpp`) returns early without a buffer, `bufTiles` stays 0 and `TilesCheck` returns at once — while the sim still pours, deterministically (lockstep, fixed dt). It is quick and reproducible with `RAYLIBGAME_NO_GL=1`; startup prints "null GL (no GPU context: GPU paths off, the sim runs on the CPU)". It is **not** the run-wide load cascade (`tools-and-ci.runner-slots-and-locks`: one load event leaves many scenarios RUNNING/TIMEOUT). The harness has no SKIP verdict: a scenario that cannot run says so with one passing check named "SKIP: ..." (`tests/scenarios/net_creative_fly.cpp`); hosted shards use `nogl_exclude.txt` instead.

**Not:** do not add a GPU-only check to a scenario without setting `needsGpuFluid`; it would go red on the cpu job and look like a regression. Do not flag a scenario whose GPU checks are behind `if (gpu)`.
