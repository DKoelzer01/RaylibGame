---
id: water.gotcha-asleep-bench-scene
title: The asleep bench lake's awake mean depends on the census window: 60 ticks read three quarters awake, the 600-tick default two fifths over all ticks but three fifths over its last 100
kind: gotcha
area: water
topics: [bench, cpu-fluid, sleep]
sources: [src/engine/fluid.cpp:RunCpuBench, src/engine/fluid.cpp:AsleepBenchScene, "#747"]
paths: [src/engine/fluid.cpp]
confidence: session-claim
verified: 2026-12-13 cpu-fluid-asleep-bench-redo-747
status: draft
---
RunCpuBench's census counts, per tick before CpuTick, the bricks with ready && active (awakeSum) and fills res.awakeMean = awakeSum / ticksRun (src/engine/fluid.cpp:RunCpuBench). RunCpuBench also fills gCpuBenchCensus's tail fields: tailAwakeMean / tailSteadyMean / tailAsleepMean are per-tick means over the run's last 100 ticks (a ring of the pre-CpuTick census counts, capped at ticksRun), tailTicks is the ring's tick count, finalAwake the ready && active count after the last repeat's last tick, site still alive (src/engine/fluid.cpp:RunCpuBench). RAYLIBGAME_BENCH_SCENE picks the scene: unset or any other value runs BenchScene, "asleep" and "asleep-still" run AsleepBenchScene, a 324-brick (18 x 18) lake born asleep; "asleep" pours one ripple at one edge, "asleep-still" pours nothing so every brick stays asleep and a tick measures the scan alone. The read is in the FluidSimSwitchAudit kNonSim list.

Gotcha: the figures are window-dependent, and the lake does not settle within the default run. A 60-tick run (earlier job 20261213-133740882) read awake 247.5 / steady 0 / asleep 76.5 bricks per tick. Sandbox runs of the current build (sandbox log 20261213-150658 for the 600-tick default, 3 repeats; 20261213-150558 for the 120-tick test): 600 ticks x 3 repeats read awake 131.6 / steady 0 / asleep 192.4 over every tick, but awake 196.2 / asleep 127.8 over the last 100 ticks, with 210 bricks awake after the last repeat's last tick. So the tail is busier than the all-tick mean: the ripple is still moving at the end of the default run, and the all-tick mean understates the late-run awake count. The 120-tick test run reads awake 141.0 / asleep 183.0 over all ticks and awake 126.3 / asleep 197.7 over its last 100, with 47 awake at the end. A "most bricks sleep" bound on the rippled scene stays unsatisfiable; assert only conservation plus that the census sees both awake and asleep. The tail means are the end-of-window read; the asleep-still variant keeps its tail asleep mean exactly 324.

Three bench-path facts: "asleep" and "asleep-still" both run AsleepBenchScene(still) (src/engine/fluid.cpp:AsleepBenchScene): STILL=0 ("asleep") pours one ripple column (3 x 3 cells, two water levels above the lake surface) on the brick at bi == 9, bj == 17, the only brick born awake (src/engine/fluid.cpp:AsleepBenchScene); STILL=1 ("asleep-still") pours nothing and every one of the 324 bricks is born asleep. The steady mean is structurally 0 in this bench: Brick::steady is only ever set true in RunJob's publish lambda (src/engine/fluid.cpp:1789), which the bench never reaches: it calls CpuTick directly (src/engine/fluid.cpp:3741), not the job path. Evaporation never fires in RunCpuBench: it resets cpuEvapTick = 0 before every CpuTick (src/engine/fluid.cpp:3737) and evaporation fires only every kEvapEvery = 2400 substeps.

The bench census counts awake and steady disjointly (a steady brick is awake and kept running, src/engine/fluid.cpp:Brick::steady), so awake + steady + asleep sums to every brick of the scene; res.awakeMean keeps counting ready && active including steady.
