---
id: lighting.gotcha-plot-remove-box-rescan
title: "Plot::remove pays a full rebuildBox pass only when a face cell goes; markDirty scans the microSkyCache"
kind: gotcha
area: lighting
topics: [plots, performance, micro]
sources: ["src/engine/plots.cpp:Plot::remove", "#2733", "#3405"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
verified: 2026-12-13 kb-sim-lighting-cards-3893g
status: draft
---
**Edit cost in Plot (plots.cpp).** `place`/`retype` are O(footprint) (per cell: cells-map write, `markDirty`, `changedCells` push; `place` also grows the box and pushes into the section cells list). `remove` is O(plot cells): per-cell erase, `markDirty`, a linear swap-out scan of the section's cells list, then `rebuildBox()` (#2733) re-grows the box over every cell - but since #3564 only when a removed footprint cell's x, y or z equals boxMin or boxMax on any axis: an interior removal skips the full-plot pass that cost 1.25 s per edit frame at 1M parts (mega bench, #3564).

**The box is a conservative pre-test: a superset after removal is correct.** `boxMin`/`boxMax` (src/engine/plots.h) feed `boxOverlaps` (the early-out in `touchesPart`, `collideSphere` and `collideSphereD`, which also checks the micro-cell box) and `Plot::raycast`'s slab test (#2733); a box that is too big only skips less, so no result changes; a rescan is only needed if a removed cell was on the box boundary or the plot emptied. `retype` never grows the box (it keeps the same footprint cells); only `place` calls `growBox`.

**`markDirty`, per footprint cell, walks the whole microSkyCache** (#3405 M12): it touches the cell's and six neighbours' sections, marks the micro mesh dirty, then scans `microSkyCache` end to end, erasing entries within 20 cells in x/z and at or below y + 1 of the edited cell - cost scales with cache size, not footprint.
