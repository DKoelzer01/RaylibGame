---
id: water.gotcha-asleep-bench-scene
title: The asleep bench lake's awake mean depends on the census window: 60 ticks read three quarters awake, the 600-tick default about two fifths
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

Gotcha: the figures are window-dependent - the all-tick awake mean mixes the settling transient with the quiet tail. A 60-tick run read awake 247.5 / steady 0 / asleep 76.5 bricks per tick; the 600-tick default reads about awake 131.6 / asleep 192.4, because the wave crossing of the 18 x 18 lake takes about 530 ticks, so 600 ticks barely covers one crossing. A "most bricks sleep" bound on the rippled scene stays unsatisfiable; assert only conservation plus that the census sees both awake and asleep. The tail means are the end-state read; the asleep-still variant keeps its tail asleep mean exactly 324.

Three bench-path facts: "asleep" and "asleep-still" both run AsleepBenchScene(still) (src/engine/fluid.cpp:AsleepBenchScene): STILL=0 ("asleep") pours one ripple column, born awake, at the edge (bi == 9, bj == 17, two extra water levels above the lake surface); STILL=1 ("asleep-still") pours nothing and every one of the 324 bricks is born asleep. The steady mean is structurally 0 in this bench: Brick::steady is only ever set true in RunJob's publish lambda (src/engine/fluid.cpp:1789), which the asleep bench's bricks never reach. Evaporation never fires in RunCpuBench: it resets cpuEvapTick = 0 before every CpuTick (src/engine/fluid.cpp:3729) and evaporation fires only every kEvapEvery = 2400 substeps.

The bench census counts awake and steady disjointly (a steady brick is awake and kept running, src/engine/fluid.cpp:Brick::steady), so awake + steady + asleep sums to every brick of the scene; res.awakeMean keeps counting ready && active including steady.
