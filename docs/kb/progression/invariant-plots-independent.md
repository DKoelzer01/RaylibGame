---
id: progression.invariant-plots-independent
title: A plot's tick depends only on that plot
kind: invariant
area: progression
topics: [determinism, factory, threads]
sources: [src/engine/factory.cpp:TickPlots, src/engine/factory.cpp:GrantDeposits, src/engine/factory.cpp:StateHash, src/engine/rotationplot.h]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 coordinator-15
status: reviewed
---
`TickPlot` changes the sim state of its own `PlotSim` only (machines, nets, belts, rotation). It also reads shared data (the recipe
tables, `tickCount`, `depositLeft`), and for a plot with ruin caches writes that plot's entries in `cacheCharge` under a lock. Power nets, item nets, belts and
shafts never cross a plot boundary. So plots can tick on any worker in any order with the same result.

The one shared thing, ore deposits, is handled before the plots in the serial `GrantDeposits()` (drills sorted by body,
plot, part), which grants each drill its units (`kDrillGrant`).

**Guard:** `Factory.PlotsTickedOnFourWorkersMatchOneWorker` compares `Factory::StateHash()` (plots sorted by body and
plot id).

**If broken:** results depend on thread timing: the hash differs run to run, host and client disagree, and thread timing
shows only with 800 or more machines due in a tick (below `kParallelMinMachines` plots tick serially, so small tests would not
see it).

**Do not** add a global counter, a shared cache or a cross-plot link written inside `TickPlot`. Put shared work in a
serial phase of `SimLoop`. The hash does not cover all state: see `progression.gotcha-statehash-coverage`.
