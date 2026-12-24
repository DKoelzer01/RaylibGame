---
id: progression.switch-factory-workers
title: RAYLIBGAME_FACTORY_WORKERS (plot worker threads)
kind: switch
area: progression
topics: [factory, threads, performance, env]
sources: [src/engine/factory.cpp:kMaxWorkers, src/engine/factory.cpp:kHardwareThreadsPerWorker, src/engine/factory.cpp:kParallelMinMachines, "docs/notes/architecture.md"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab6 kb-progression3-g1
status: reviewed
---
`RAYLIBGAME_FACTORY_WORKERS=N` (`getenv` and `atoi`, variable `workerCount`) sets how many threads tick plots, the
factory thread included, clamped to 1..4 (`kMaxWorkers` = 4). `0` or text gives 1; there is no "off" value.
- `workerCount` is a namespace-scope static initializer (src/engine/factory.cpp): the variable is read
  once at program start, so setting RAYLIBGAME_FACTORY_WORKERS inside a test has no effect; unit tests vary the
  worker count explicitly (`RunChains(bool sleep, int workers = 1)`, src/engine/factory.cpp), which is how
  `Factory.PlotsTickedOnFourWorkersMatchOneWorker` gets its 1, 2 and 4.
- **Default:** one per 4 hardware threads (`kHardwareThreadsPerWorker`), clamped to 1..4. An 8-thread PC gets 2
  (`RAYLIBGAME_CPU_THREADS` lowers the thread count this uses, `src/engine/utils/cputhreads.h`).
- A tick is split only when the plots due that tick hold at least `kParallelMinMachines` (800) machines
  (`TickPlots`); below that they tick serially on the factory thread.

docs/notes/architecture.md says "worker threads <= 4 and <= half the cores"; the code divides by 4, not 2.

The result must not depend on the count: `Factory.PlotsTickedOnFourWorkersMatchOneWorker`. Use `=1` to rule threading
in or out of a bug. Timing numbers need a -O3 build and a quiet slot (CLAUDE.md).
