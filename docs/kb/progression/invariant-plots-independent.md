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
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
`TickPlot` reads and writes only its own `PlotSim` (machines, nets, belts, rotation). Power nets, item nets, belts and
shafts never cross a plot boundary. So plots can tick on any worker in any order with the same result.

The one shared thing, ore deposits, is handled before the plots in the serial `GrantDeposits()` (drills sorted by body,
plot, part), which grants each drill its units (`kDrillGrant`).

**Guard:** `Factory.PlotsTickedOnFourWorkersMatchOneWorker` compares `Factory::StateHash()` (plots sorted by body and
plot id).

**If broken:** results depend on thread timing: the hash differs run to run, host and client disagree, and bugs appear
only with 800 or more machines (below `kParallelMinMachines` plots tick serially, so small tests would not see it).

**Do not** add a global counter, a shared cache or a cross-plot link written inside `TickPlot`. Put shared work in a
serial phase of `SimLoop`. The hash does not cover all state: see `progression.gotcha-statehash-coverage`.
