---
id: water.gotcha-asleep-bench-scene
title: The asleep bench's awakeMean is a whole-run blend that depends on the census window; STILL=0 means stirred, not still
kind: gotcha
area: water
topics: [bench, cpu-fluid, sleep]
sources: [src/engine/fluid.cpp:RunCpuBench, src/engine/fluid.cpp:AsleepBenchScene, src/engine/fluid.cpp:CpuTick, src/space/main.cpp:benchFluidCpuTicks, "#747"]
paths: [src/engine/fluid.cpp, src/space/main.cpp]
confidence: code-verified
verified: 2026-12-13 7fb4b002 kb-water-testmap-correction-3893h
status: draft
---
RunCpuBench's census counts, per tick before CpuTick, the bricks with ready && active (awakeSum) and fills res.awakeMean = awakeSum / ticksRun (src/engine/fluid.cpp:RunCpuBench). RunCpuBench also fills gCpuBenchCensus's tail fields: tailAwakeMean / tailSteadyMean / tailAsleepMean are per-tick means over the run's last 100 ticks (a ring of the pre-CpuTick census counts, capped at ticksRun), tailTicks is the ring's tick count, finalAwake the ready && active count after the last repeat's last tick, site still alive (src/engine/fluid.cpp:RunCpuBench). RAYLIBGAME_BENCH_SCENE picks the scene: unset or any other value runs BenchScene, "asleep" and "asleep-still" run AsleepBenchScene, a 324-brick (18 x 18) lake born asleep; "asleep" pours one ripple at one edge, "asleep-still" pours nothing so every brick stays asleep and a tick measures the scan alone. The read is in the FluidSimSwitchAudit kNonSim list.

Gotcha: the figures are window-dependent, not an end-state. The census sums accumulate over every tick of every repeat and are divided by ticksRun once, at the end of the run (src/engine/fluid.cpp:RunCpuBench), so awakeMean is a whole-run blend: a longer window weights the quieter late ticks and reads lower for the same scene. The tail means and finalAwake are the end-of-window read: on the rippled scene the lake has not settled by the end of the default window, so the tail reads busier than the all-tick mean. The bench's only sleep rule is the idle rule in CpuTick (idle += n > kSleepSteps, n the substeps per tick), and the ripple's wake cascade keeps re-stirring the lake, so a large awake mean there is expected physics plus averaging, not evidence that bricks fail to sleep. A "most bricks sleep" bound on the rippled scene stays unsatisfiable; assert only conservation plus that the census sees both awake and asleep. The window defaults live in src/space/main.cpp (benchFluidCpuTicks / benchFluidCpuRepeats); the asleep unit test FluidCpuBench.AsleepSceneConservesWaterAndCensusSeesAwakeAndAsleep runs a shorter window than the flag default. The asleep-still variant keeps its awake mean at exactly 0 and its tail asleep mean at exactly 324.

Three bench-path facts. The flag is a double negative: --bench-fluid-cpu-asleep [TICKS] [REPEATS] [STILL] (src/space/main.cpp) - STILL=0, the default, means NOT still: the "asleep" scene pours one ripple column (3 x 3 cells, two water levels above the lake surface) on the brick at bi == 9, bj == 17, the only brick born awake; STILL=1 runs "asleep-still", which pours nothing and is born with every one of the 324 bricks asleep (src/engine/fluid.cpp:AsleepBenchScene). The steady mean is structurally 0 in this bench: Brick::steady is only ever set true in RunJob's publish lambda, which the bench never reaches - RunCpuBench calls CpuTick directly, not the job path. Evaporation never fires in RunCpuBench: it resets cpuEvapTick = 0 before every CpuTick, and evaporation fires only every kEvapEvery substeps.

The bench census counts awake and steady disjointly (a steady brick is awake and kept running, src/engine/fluid.cpp:Brick::steady), so awake + steady + asleep sums to every brick of the scene; res.awakeMean keeps counting ready && active including steady.
