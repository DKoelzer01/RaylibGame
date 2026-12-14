---
id: water.gotcha-part-snapshots
title: Fluid part snapshots: immutable solid sets, no micro bits, and at most 4 section keys per placed cell
kind: gotcha
area: water
topics: [fluids, plots, parts, snapshots, sections]
sources: [src/engine/fluid.cpp:UpdatePartSnaps, src/engine/fluid.cpp:BuildPlotSnap, src/engine/fluid.cpp:PlotSnap, src/engine/plots.cpp:Plot::markDirty, src/engine/plots.cpp:Plot::touchSection, src/engine/plotmicro.cpp, "#3652", "#3405", "#3564", src/engine/plots.h:Plot::readSections]
paths: [src/engine/fluid.cpp, src/engine/plots.cpp, src/engine/plotmicro.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 ede4e5f6 kb-water-sleep-3893i
status: draft
---
`UpdatePartSnaps` (main thread, every 25 ms tick) copies each plot's solid cells into `PlotSnap` sets that classification jobs read through `shared_ptr<const ...>`. Since #3652 it is incremental: unchanged plots share the pointer, a plot-id map replaces the linear match, and changed plots take only the sections the plot's change ring delivered (full rebuild when the ring lost entries).

- **Immutable once published:** readers (`solidAt`, `near`, `cellSolid`) run on job threads. A change replaces the set (copy-on-write: `make_shared` of the old), never mutates in place. The old/new diff pushes 2 m-bucket terrain-edit Commands under `cmdMx`; a first build above 4096 buckets skips them (load path). Bucket order is `unordered_map` order: tests compare sorted keys.
- **No micro bits:** `BuildPlotSnap` reads `pl.cells` only. Micro edits (`Plot::microApply`) move the micro version, not `Plot::version`, so a micro-only edit produces no rebuild and no commands. A reader wanting micro-aware solids must read the bits explicitly.
- **At most 4 section keys per placed cell:** `Plot::markDirty(cell)` makes 7 `touchSection` calls - the cell's own section plus its six face neighbours' sections - but `touchSection` adds at most one ring entry per section per version bump (`if (s.version != version)`), and `readSections` delivers distinct keys. One placed cell delivers 1 section key when interior (local coords 1..kSectionCells-2 on every axis), 2 for a face cell, 3 for an edge cell, 4 for a corner cell - never 7; a multi-cell part delivers the union over its cells (section keys are cell / kSectionCells). A test asserting "1 section per place" is wrong for any cell on a section boundary.
- **Incremental, not cheap:** the incremental path still costs O(the plot's solid cells) per edit: a changed plot copies its whole solid set (`make_shared` of the old one), then iterates the whole copy to split delivered cells from untouched ones. Every tick also scans every plot's `version` of every planetoid (O(numPlots) per tick), so one huge plot pays O(total parts) per edit (#3564). `Plot::version` bumps in `Plot::place`, `Plot::remove` and `Plot::retype` (plots.cpp), and `UpdatePartSnaps` is `readSections`' only game-side caller (its other callers are the unit tests in plots.cpp).

**Not:** do not mutate a published solid set, and do not expect version-based readers to see micro edits.
