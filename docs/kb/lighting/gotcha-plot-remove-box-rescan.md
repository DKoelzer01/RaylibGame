---
id: lighting.gotcha-plot-remove-box-rescan
title: "Plot edit cost: remove shrinks the box incrementally; markDirty looks up a 41x41 sky-cache window"
kind: gotcha
area: lighting
topics: [plots, performance, micro]
sources: ["src/engine/plots.cpp:Plot::remove", "src/engine/plots.cpp:Plot::shrinkBox", "src/engine/plots.cpp:Plot::markDirty", "src/engine/plots.cpp:Plot::microSnapshot", "#3405", "#3564"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
`place` is O(footprint) (cells-map write, `markDirty`, section cell list, `changedCells`, `growBox`). `remove` is O(footprint x section cells): it swaps each cell out of its section's list, then `Plot::shrinkBox` updates per-axis counts (`axisX/Y/Z`) in O(log n), zone `plot shrinkBox` (#3564). It no longer re-walks the plot: `rebuildBox` has no caller.

`boxMin` / `boxMax` (src/engine/plots.h) are the early-out for `touchesPart`, `collideSphere`, `collideSphereD` and `Plot::raycast`.

**`markDirty`** (zone `plot markDirty`), per footprint cell: bumps `farVersion`, touches the cell's and six neighbours' sections, marks the micro mesh dirty, and looks up the 41 x 41 (x, z) columns of `microSkyCache` within 20 cells, erasing probes at or below y + 1: 1681 lookups per cell however big the cache.

**`microSkyCache` is main-thread only** (`Plot::microCellSky`, no lock). The micro mesh job gets a shared_ptr copy of the `MicroSectionInput` that `Plot::microSnapshot` filled on the main thread, never the Plot or the cache. Moving the snapshot into the job would need a lock.
