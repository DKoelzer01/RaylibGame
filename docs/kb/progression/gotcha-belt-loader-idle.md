---
id: progression.gotcha-belt-loader-idle
title: "Belt loaders: the wake pass spends Machine::dirty before StepBelts, so it must also clear the idle flag"
kind: gotcha
area: progression
topics: [factory, belts]
sources: [src/engine/factory.cpp:TickPlot, src/engine/factory.cpp:StepBelts, "#4877"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-D
status: draft
---
**Trap.** In `TickPlot` the wake pass for changed machines runs before the item nets and `StepBelts` (last), and sets `m.dirty = false`. A belt that feeds a chest marks it dirty inside `StepBelts`, after that pass; the next tick's pass spends the flag before the loader looks. `beltsInto` holds only the lines that END in a machine, so it does not wake that chest's loader.

**What holds it.** `PlotSim::beltLoads` is (line, source machine), one entry per loading line; `beltLoaderIdle` is parallel to it, runtime only (never saved or hashed). The wake pass clears the flag of every loader whose source is the dirty machine; `StepBelts` also rescans when the line is awake or the source is dirty (set by item nets after the pass). A new content-change signal must pass both.

Tests: `Factory.AnIdleBeltLoader*`, `Factory.ASideBeltMergeWakesAnIdleLoader`, `Factory.ARebuildClearsTheBeltLoaderIdleFlags`.
