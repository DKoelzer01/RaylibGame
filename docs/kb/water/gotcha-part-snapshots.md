---
id: water.gotcha-part-snapshots
title: Fluid part snapshots: immutable solid sets, no micro bits, and 7 sections per markDirty
kind: gotcha
area: water
topics: [fluids, plots, parts, snapshots, sections]
sources: [src/engine/fluid.cpp:UpdatePartSnaps, src/engine/fluid.cpp:BuildPlotSnap, src/engine/fluid.cpp:PlotSnap, src/engine/plots.cpp:Plot::markDirty, src/engine/plots.cpp:Plot::touchSection, src/engine/plotmicro.cpp, "#3652", "#3405", "#3564"]
paths: [src/engine/fluid.cpp, src/engine/plots.cpp, src/engine/plotmicro.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 71040693 p3564-edit-cards-966-970
status: draft
---
`UpdatePartSnaps` (main thread, every 25 ms tick) copies each plot's solid cells into `PlotSnap` sets that classification jobs read through `shared_ptr<const ...>`. Since #3652 it is incremental: unchanged plots share the pointer, a plot-id map replaces the linear match, and changed plots take only the sections the plot's change ring delivered (full rebuild when the ring lost entries).

- **Immutable once published:** readers (`solidAt`, `near`, `cellSolid`) run on job threads. A change replaces the set (copy-on-write: `make_shared` of the old), never mutates in place. The old/new diff pushes 2 m-bucket terrain-edit Commands under `cmdMx`; a first build above 4096 buckets skips them (load path). Bucket order is `unordered_map` order: tests compare sorted keys.
- **No micro bits:** `BuildPlotSnap` reads `pl.cells` only. Micro edits (`Plot::microApply`) move the micro version, not `Plot::version`, so a micro-only edit produces no rebuild and no commands. A reader wanting micro-aware solids must read the bits explicitly.
- **7 sections per edit:** `Plot::markDirty(cell)` touches the cell's section and its six face-neighbour sections; `touchSection` dedups one ring entry per section per version. One placed part can deliver up to 7 section keys (keys are cell / 16). A test asserting "1 section per place" is wrong.
- **Incremental, not cheap:** the incremental path still costs O(the plot's solid cells) per edit: a changed plot copies its whole solid set (`make_shared` of the old one), then iterates the whole copy to split delivered cells from untouched ones. Every tick also scans every plot's `version` of every planetoid (O(numPlots) per tick), so one huge plot pays O(total parts) per edit (#3564). `Plot::version` bumps in `Plot::place`, `Plot::remove` and `Plot::retype` (plots.cpp), and `UpdatePartSnaps` is `readSections`' only game-side caller (its other callers are the unit tests in plots.cpp).
- **What the incremental path still costs:** a changed plot copies the whole old solid set (`make_shared` of it - one copy per edit), then re-iterates the delivered sections, splitting them into touched (erased, tracked) and untouched (kept). The full `BuildPlotSnap` fallback fires on `rd.lost` **or** an empty delivered set (ring gap, or belt / adopt bump: everything changed once). `Plot::readSections` has no game-side caller besides `UpdatePartSnaps` (the rest are unit tests).

**Not:** do not mutate a published solid set, and do not expect version-based readers to see micro edits.
