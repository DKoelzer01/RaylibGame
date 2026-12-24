---
id: water.gotcha-pack-copies-sleeping-slots
title: "Sleeping slots' g.b copies are still read by the kernel: pack cannot skip them"
kind: gotcha
area: water
topics: [fluids, cpu-tick, kernel, pack]
sources: [src/engine/fluidkernel.cpp:colPair, src/engine/fluidkernel.cpp:RunPass, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:CensusCollect, "#747"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: draft
---
Skipping the CPU pack's g.b copy (brick cell data) for sleeping bricks was considered and ruled out. `colPair` in src/engine/fluidkernel.cpp reads a sleeping neighbour's packed cells directly (`sleepNb = !side.proc`, the run walk, the `wakesNeighbour` wake flags, #855), and `RunPass` ping-pongs the grid halves, so pass 1 onward reads a sleeping slot's cells from the g.b copy the pack wrote: `CpuTick`'s pack (`ParallelSlots`, src/engine/fluid.cpp) copies every slot, and pass 0 never rewrites out-of-list slots. A packed slot missing a sleeping brick's copy changes physics. Any awake-list or slot-packing redesign must keep copying every slot's g.b, or prove the reader never touches sleeping entries. Related: the default `CpuTick`'s empty-list branch still runs `CensusCollect` with `flags = nullptr` (under `gFluidCensus`), so it counts a census tick even when no brick is in the list; `CpuTickPersistent`'s empty-list branch does not.
