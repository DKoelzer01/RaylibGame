---
id: water.gotcha-fluid-search-anchors
title: Where bricks get woken in fluid.cpp, and the #747 comment umbrella
kind: gotcha
area: water
topics: [fluids, wake, sleep, cpu-tick]
sources: [src/engine/fluid.cpp:GpuReadback, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 7887fb74 kb-water-cards-3893f
status: draft
---
**Three wake paths, one stat.** `wakeGpu` is incremented at exactly three sites in `src/engine/fluid.cpp` (`GpuReadback`, `CpuTickPersistent`, `CpuTick`), each guarded by `if (br->settled) { ++wakeGpu; br->settled = false; }`. The wake statement itself (`o->active = true; o->idle = 0;`) occurs six times: twice per path (the `RunsBeside` loop and the face-request wake); the GPU path ages a sleeping brick with `(br->idle += G.lastN)`, the CPU paths with `(br->idle += n)`. A grep for the wake statement finds six hits, not three; grep `wakeGpu` for the paths.

**#747 is a comment umbrella, not one bug:** `src/engine/fluid.cpp` carries `#747` hits across unrelated features (ring trim, tick timing, `ParallelSlots` sizing, dry-cell skip history, bench scenes). Do not read a `#747` citation as one defect.
