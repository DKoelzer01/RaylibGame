---
id: water.gotcha-steady-bench-evap-reset
title: "CPU fluid tick benches reset cpuEvapTick every tick: evaporation cannot fire in them"
kind: gotcha
area: water
topics: [fluids, bench, evaporation, testing]
sources: [src/engine/fluid.cpp:RunSteadyBench, src/engine/fluid.cpp:CpuTick, src/space/main.cpp, "#4166", "#3681", "#747"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: draft
---
Fluid::RunSteadyBench (fluid.cpp) sets cpuEvapTick = 0 before every CpuTick(3), in both the steady settle loop and the measurement tick loop, and RunCpuBench does the same, so the counter never accumulates past one tick's worth of substeps. The CPU kernel's schedule is p.evaporate = !noEvap && ++cpuEvapTick % (kEvapEvery * SubstepScale()) == 0 per substep, with kEvapEvery = 2400, and a tick runs 3 * SubstepScale() substeps, so the fire condition can never be reached from a per-tick reset: evap and filmEvap (the same schedule, RAYLIBGAME_FILM_EVAP) cannot fire in a RunCpuBench or RunSteadyBench run, including the default 600-tick --bench-fluid-cpu-canal/-river. A unit test that wants the fire primes cpuEvapTick = kEvapEvery - 1. Consequence for #4166: a mass delta in a canal or river bench run is a conservation defect, not evaporation (--bench-fluid-cpu-canal-steady has a source and a sink, so its mass may move).
