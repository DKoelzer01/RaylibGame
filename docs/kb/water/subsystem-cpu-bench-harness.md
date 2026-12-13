---
id: water.subsystem-cpu-bench-harness
title: The CPU fluid bench harness: RunCpuBench, its scenes and exact mass
kind: subsystem
area: water
topics: [fluids, bench, testing]
sources: ["src/engine/fluid.cpp:RunCpuBench", "src/space/main.cpp", "#931", "#936", "#747", "#3650", "#472"]
paths: [src/engine/fluid.cpp, src/space/main.cpp]
confidence: code-verified
status: draft
---
Fluid::RunCpuBench(lake, ticks, repeats, bricks) (fluid.cpp) builds a scene, runs it headless, returns a Fluid::CpuBenchResult: slots, lod, ms per tick, awakeMean, lodSkippedMean, farSkippedMean, volumeStart/volumeEnd, massOk. Scenes: BenchScene (Classify, hand-wired nbr; lake floods, default wets west-edge columns) and PublishBenchScene (publish cost; bricks born asleep: ready = true, active = false, idle = kSleepSteps + 1). main.cpp entry points: --bench-fluid-cpu [TICKS] [REPEATS] / --bench-fluid-cpu-lake (#3650), --bench-fluid-cpu-canal / --bench-fluid-cpu-river (#747, steady flow), --bench-fluid-publish (#472); all headless (no world, no window); the cpu and steady benches exit 1 when mass changed (massOk false), the publish bench only reports timings.

Exact mass is the contract: RunCpuBench resets cpuEvapTick to 0 at every tick start and a tick runs far fewer substeps than kEvapEvery, so evaporation never fires during a bench and volumeEnd must equal volumeStart (massOk; TEST(FluidCpuBench, SceneVolumeConservedOver50Ticks)). RAYLIBGAME_BENCH_FOCUS_OFFSET (getenv in RunCpuBench) is the precedent for bench env hooks: a new getenv/EnvFlag read in fluid.cpp goes in the sim-switch audit (water.contract-fluid-sim-switches).
