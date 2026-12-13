---
id: progression.factory-thread-and-tick
title: The factory thread and what one tick does
kind: subsystem
area: progression
topics: [factory, threads, determinism]
sources: [src/engine/factory.cpp:SimLoop, src/engine/factory.cpp:TickPlot, src/engine/factory.cpp:ApplyLayout, src/engine/factory.h:Sync, "#997", "#1524"]
paths: [src/engine/factory.cpp, src/engine/factory.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: reviewed
---
The factory runs on its own thread (`SimLoop` in `src/engine/factory.cpp`), one tick per granted credit, 20 ticks per
second of game time (`kTicksPerSecond = 20`).

**One tick, in order:**
1. Commands from the main thread: reset, plot moves, layouts (`ApplyLayout`), near points (`SetNear`), item messages
   (insert, extract, seed, take, fuel, water, fire, crank, strike, mode or pick, cache spend).
2. Per plot: rotate the near buckets, `UpdateMode`, `AdvanceSummary` (every 10 s, staggered), and the step size `StepOf`.
3. `GrantDeposits()`: serial, drills sorted by body, plot, part.
4. `TickPlots`: `TickPlot` for every plot due this tick; on several threads only when those plots hold at least `kParallelMinMachines` (800) machines.
5. Statistics roll once a second; views are published; the tick counter goes up.

**`TickPlot`, in order:** `MbDemand` -> `RotationStep` -> power nets -> `MbTakePower` -> `MbStep` -> publish cache lock charges (they charge in the power step) ->
machines -> status ticks -> wake nets and belts of changed machines -> conveyor item nets -> `StepBelts`.

**Main thread side.** `Factory::Sync(Scene&)` sends a `LayoutMsg` when a plot's `version` or its formed-structure list
changes, and hands finished results to the inventory. `ApplyLayout` keeps a machine's state when its part index and type
match; a removed machine's contents are refunded to the player (fluid items are not).

**Layout edits are not periodic.** `ApplyLayout` runs only from the layout queue when the player edits a plot; layout-derived sim state is rebuilt only on those edits (belts by `BuildBelts`, `src/engine/factory.cpp`, which filters runs with `kind == ConduitKind::Belt`), and a machine's contents may be refunded or dropped across a rebuild.

**Locks.** `simMutex` (sim state, held for a tick), `queueMutex` (main-to-sim queues), `viewMutex` (views and results).

**Why.** A fixed order with per-plot state gives the same result on one worker or four, and on host and client.

**Do not.**
- Do not call `Factory::View()` for many machines: it follows one machine at a time. Use `Factory::Working`,
  `WatchMany`/`Watched`, `WorkingParts`.
- Do not keep item ids across runs: `Tables::item()` interns names per process; saves and the wire use names.
- Do not add work between plots inside `TickPlot`: anything shared goes in a serial phase like `GrantDeposits`.
