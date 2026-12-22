---
id: water.subsystem-cpu-bench-harness
title: "The CPU fluid bench harness: RunCpuBench, its scenes and exact mass"
kind: subsystem
area: water
topics: [fluids, bench, testing]
sources: ["src/engine/fluid.cpp:RunCpuBench", "src/space/main.cpp", "#931", "#936", "#747", "#3650", "#472"]
paths: [src/engine/fluid.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck-w2
status: draft
---
Fluid::RunCpuBench(lake, ticks, repeats, bricks) (fluid.cpp) builds a scene, runs it headless, returns a Fluid::CpuBenchResult: slots, lod, ms per tick, awakeMean, lodSkippedMean, farSkippedMean, volumeStart/volumeEnd, massOk. RunCpuBench scenes: BenchScene by default (Classify, hand-wired nbr; lake wets every brick, else the west half), or BenchSceneDam / AsleepBenchScene via RAYLIBGAME_BENCH_SCENE (dam, asleep, asleep-still). RunSteadyBench uses BenchCanalScene; RunPublishBench uses PublishBenchScene (bricks born asleep: ready = true, active = false, idle = kSleepSteps + 1). main.cpp entry points: --bench-fluid-cpu [TICKS] [REPEATS] / --bench-fluid-cpu-lake (#3650), --bench-fluid-cpu-dam, --bench-fluid-cpu-asleep, --bench-fluid-cpu-canal / -river / -canal-steady (#747), --bench-fluid-publish (#472); all headless (no world, no window); the cpu and steady benches exit 1 when massOk is false (any mass change; canal-steady only past 5% drift), the publish bench only reports timings.

Exact mass is the contract: RunCpuBench resets cpuEvapTick to 0 at every tick start and a tick runs far fewer substeps than kEvapEvery, so evaporation never fires during a bench and volumeEnd must equal volumeStart (massOk; TEST(FluidCpuBench, SceneVolumeConservedOver50Ticks)). RAYLIBGAME_BENCH_FOCUS_OFFSET (getenv in RunCpuBench) is the precedent for bench env hooks: a new getenv/EnvFlag read in fluid.cpp goes in the sim-switch audit (water.contract-fluid-sim-switches).
