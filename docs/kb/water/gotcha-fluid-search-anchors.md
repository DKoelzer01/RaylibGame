---
id: water.gotcha-fluid-search-anchors
title: Where bricks get woken in fluid.cpp, and the #747 comment umbrella
kind: gotcha
area: water
topics: [fluids, wake, sleep, cpu-tick]
sources: [src/engine/fluid.cpp:Touch, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w1
status: draft
---
**Two kernel wake paths, one stat.** `wakeGpu` (the name predates #4907) is incremented at two sites in `src/engine/fluid.cpp`, in `CpuTickPersistent` and `CpuTick` (the default), each `if (br->settled) { ++wakeGpu; br->settled = false; }`. The neighbour wake (`active = true; idle = 0`) occurs three times in each: after a changed brick (`RunsBeside` loop), on a flow start/stop edge (`flowEdge`) and on a face request. A grep for it finds six hits; grep `wakeGpu` for the paths. Commands, springs (sources), levelling and displaced water wake through `Touch` (stat `wakeTouch`); new or edit-reclassified bricks are set active in `Classify`, and `RunJob` `Touch`es their neighbours. A skipped or quiet brick ages with `idle += n`.

**#747 is a comment umbrella, not one bug:** `src/engine/fluid.cpp` carries `#747` hits across unrelated features (ring trim, tick timing, `ParallelSlots` sizing, dry-cell skip history, bench scenes). Do not read a `#747` citation as one defect.
