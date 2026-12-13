---
id: water.invariant-cpu-bench-exact-conservation
title: "RunCpuBench never evaporates: bench conservation asserts are exact"
kind: invariant
area: water
topics: [fluids, benches, testing, conservation]
sources: [src/engine/fluid.cpp:RunCpuBench, "#747", "#454"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**RunCpuBench** resets cpuEvapTick = 0 at the start of every tick ("the reset keeps repeats identical, mass exact"), and the evaporation gate kEvapEvery * SubstepScale() substeps (kEvapEvery in fluid.cpp, #454) is far larger than the substeps one bench tick runs (CpuTick(3)) - the evaporation pass never fires during a bench run.

**Consequence**: a bench scene conserves its water mass exactly - volumeEnd equals volumeStart and massOk holds - so bench tests assert exact equality, not an approximation.

**Precedent**: the unit test FluidCpuBench.SceneVolumeConservedOver50Ticks - 50 ticks, every switch mode (default, RAYLIBGAME_CPU_SLOTS, plus RAYLIBGAME_CPU_LOD) and both the lake and canal scenes.

**Open site boundaries** do not drain: the canal scene's west-edge columns have no west neighbour and still conserve.
