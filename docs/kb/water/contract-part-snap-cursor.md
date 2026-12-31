---
id: water.contract-part-snap-cursor
title: "Part-snap cursor coupling: full builds consume the ring; lost reads fall back to a full rebuild"
kind: contract
area: water
areas: [water, space]
topics: [fluids, plots, snapshots, sections]
sources: [src/engine/fluid.cpp:BuildPlotSnap, src/engine/fluid.cpp:UpdatePartSnaps, src/engine/plots.h:Plot::readSections, "#3652"]
paths: [src/engine/fluid.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893-g1
status: draft
---
The plot's section ring (writer side: `space.subsystem-plot-section-ring`) and the fluid part snapshot reader couple through one cursor, `PlotSnap::secCursor`.
- `BuildPlotSnap` (fluid.cpp) sets `ps.secCursor.seen = pl.version` on every full build: the build consumes every ring entry up to that version, so the next `readSections` delivers only entries newer than it.
- `UpdatePartSnaps`' changed-plot branch falls back to a full build (`BuildPlotSnap`, plus the `snapFullRebuilds` counter) when `rd.lost || delivered.empty()`: a lost read (cursor 0, below `ringFloor`, or older than the ring's oldest held entry) visits nothing but still sets `c.seen = version`. Belt bumps raise `ringFloor` to the new version without touching any section, so the old cursor reads lost and the whole plot's snapshot is rebuilt. `PlotSet::adopt` raises `ringFloor` too, but it also gives the plot a new id, so `UpdatePartSnaps` full-builds it as a new plot.
- `UpdatePartSnaps` is `readSections`' only game-side caller; its other callers are the `PlotSectionRing` unit tests in plots.cpp.

Contract: the incremental path depends on the cursor matching what the snapshot holds. Without the assignment every changed plot would read lost and rebuild in full, silently. Do not move the `secCursor.seen = pl.version` assignment out of `BuildPlotSnap`. Snapshot side: `water.gotcha-part-snapshots`.
