---
id: water.gotcha-fluid-fanout-cpu-threads
title: Fluid fan-outs size parts by CpuThreads(), not the job pool's worker count
kind: gotcha
area: water
topics: [fluids, jobs, threads, perf, runner]
sources: [src/engine/fluidkernel.cpp:RunPass, src/engine/fluid.cpp:ParallelSlots, src/engine/utils/cputhreads.h:CpuThreads, "#747"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df kb-fold-water-flowmeter-971-976
status: draft
---
`RunPass` (fluidkernel.cpp) and `ParallelSlots` (fluid.cpp) size a fan-out as parts = max(1, min(n, CpuThreads())) - the machine cap (utils/cputhreads.h; `RAYLIBGAME_CPU_THREADS` override), NOT the job pool's worker count (default hardware threads - 1; `RAYLIBGAME_JOB_THREADS=N`). When the pool is capped below `CpuThreads()`, helper jobs queue behind other pool work while the calling worker spin-waits at the `ParallelParts` barrier - the starvation #747 measured (about 7x slower at pool cap 8, 13x at cap 4).

Consequence: a pool-sizing change must also change the fan-out parts formula, or the barriers oversubscribe the pool; and per-pass fan-outs cannot fix small-cap starvation by pool sizing alone. See `core.job-system` (fan-out cost paragraph).
