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
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
`RAYLIBGAME_FACTORY_WORKERS=N` (`getenv` and `atoi`, variable `workerCount`) sets how many threads tick plots, the
factory thread included, clamped to 1..4 (`kMaxWorkers` = 4). `0` or text gives 1; there is no "off" value.
- **Default:** one per 4 hardware threads (`kHardwareThreadsPerWorker`), clamped to 1..4. An 8-thread PC gets 2.
- A tick is split only when the plots due that tick hold at least `kParallelMinMachines` (800) machines
  (`TickPlots`); below that they tick serially on the factory thread.

docs/notes/architecture.md says "worker threads <= 4 and <= half the cores"; the code divides by 4, not 2.

The result must not depend on the count: `Factory.PlotsTickedOnFourWorkersMatchOneWorker`. Use `=1` to rule threading
in or out of a bug. Timing numbers need a -O3 build and a quiet slot (CLAUDE.md).
