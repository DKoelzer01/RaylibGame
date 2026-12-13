---
id: water.gotcha-asleep-bench-scene
title: The asleep bench lake with its ripple is not mostly asleep: awakeMean stays near three quarters of the bricks
kind: gotcha
area: water
topics: [bench, cpu-fluid, sleep]
sources: [src/engine/fluid.cpp:RunCpuBench, src/engine/fluid.cpp:AsleepBenchScene, "#747"]
paths: [src/engine/fluid.cpp]
confidence: session-claim
verified: 2026-12-13 cpu-fluid-asleep-bench-redo-747
status: draft
---
RunCpuBench's census counts, per tick before CpuTick, the bricks with ready && active (awakeSum) and fills res.awakeMean = awakeSum / ticksRun (src/engine/fluid.cpp:RunCpuBench). RAYLIBGAME_BENCH_SCENE picks the scene: unset or any other value runs BenchScene, "asleep" and "asleep-still" run AsleepBenchScene, a 324-brick (18 x 18) lake born asleep; "asleep" pours one ripple at one edge, "asleep-still" pours nothing so every brick stays asleep and a tick measures the scan alone. The read is in the FluidSimSwitchAudit kNonSim list.

Gotcha: the ripple's waves wake most of the lake it reaches. Measured on the first asleep run (job 20261213-133740882-de98, 60 ticks): awake 247.5 / steady 0 / asleep 76.5 bricks per tick. A "most bricks sleep" bound on the rippled scene is therefore unsatisfiable - do not write one; assert only conservation plus that the census sees both awake and asleep bricks. To expose the scan cost with truly few awake bricks use the asleep-still variant (asleep mean exactly 324).

The bench census counts awake and steady disjointly (a steady brick is awake and kept running, src/engine/fluid.cpp:Brick::steady), so awake + steady + asleep sums to every brick of the scene; res.awakeMean keeps counting ready && active including steady.
