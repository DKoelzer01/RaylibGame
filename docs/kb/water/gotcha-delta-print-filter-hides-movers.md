---
id: water.gotcha-delta-print-filter-hides-movers
title: "A per-brick delta print filter bounded by the net loss hides the movers: #4166's tick-4 print showed zero bricks"
kind: gotcha
area: water
topics: [fluids, tests, instrumentation, conservation]
sources: ["src/engine/fluid.cpp:BenchCanalScene", "src/engine/fluid.cpp:BenchVolume", "src/engine/fluidkernel.cpp:colApply", "job 20261217-115841295-f69e", "#4166"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 031bbbcc kb-factcheck-water5-3893
status: draft
---
Symptom: #4166 round 1's instrumented conservation test (RiverStructuresRigConservesUnitsExactly, src/engine/fluid.cpp, job 20261217-115841295-f69e, river+structures rig from BenchCanalScene) printed 596 change ticks with zero per-brick lines - it looked like no cell moved - while the run lost exactly 2 fill units at tick 4 (3655680 -> 3655678).

Cause: the per-brick print was filtered by |d| <= tot, where d is the brick's own tick delta and tot = |now - start|, the scene's NET loss (2 at the first change tick). A one-shot loss concentrates in few cells whose individual moves dwarf the net: every losing brick moved more than 2 units, so the filter dropped every mover. Kernel drop/absorb counters added by that job (gFluidDrop/gFluidAbsorb, not in the source; gFluidDrop read exactly 2, equal to the net loss) pinpointed it anyway.

Rule: bound mover prints by an absolute floor, or print the top-K movers by |delta|, never by the net total; net-total filtering silently zeroes out exactly the concentrated leaks you are hunting.

Rig: BenchCanalScene(river=true, structures=1) stepped by hand with CpuTick(3); volumes from BenchVolume (summed fill units). Rig pitfalls: water.gotcha-cpu-rig-pitfalls. The leak was at the clamp in colApply (src/engine/fluidkernel.cpp; water.gotcha-colapply-clamp-drop).
