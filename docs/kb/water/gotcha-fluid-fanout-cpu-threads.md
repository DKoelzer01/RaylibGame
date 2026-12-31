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
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---
`RunPass` (fluidkernel.cpp) and `ParallelSlots` (fluid.cpp) size a fan-out as parts = max(1, min(n, CpuThreads())) - the machine cap (utils/cputhreads.h; `RAYLIBGAME_CPU_THREADS` override), NOT the job pool's worker count (default `CpuThreads()` - 1, at least 1; `RAYLIBGAME_JOB_THREADS=N`). With a smaller pool, helper jobs can queue behind other pool work. The caller then pulls the unclaimed parts itself (`ParallelParts`, jobsystem.h) and spin-waits only for parts a worker is running, so the fan-out runs on fewer threads than parts.

#747's analysis ranks the tick's barriers starving under a capped pool as the first cause of poor scaling (about 7x slower at pool cap 8, 13x at cap 4; docs/notes/water-one-fanout-per-tick.md). The cause is not confirmed by counters.

Consequence: a pool-sizing change does not change the parts count. See `core.job-system` (fan-out cost paragraph).
