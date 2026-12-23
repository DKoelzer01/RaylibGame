---
id: water.gotcha-part-snapshots
title: "Fluid part snapshots: immutable solid sets, no micro bits, and at most 4 section keys per placed cell"
kind: gotcha
area: water
topics: [fluids, plots, parts, snapshots, sections]
sources: [src/engine/fluid.cpp:UpdatePartSnaps, src/engine/fluid.cpp:BuildPlotSnap, src/engine/fluid.cpp:PlotSnap, src/engine/plots.cpp:Plot::markDirty, src/engine/plots.cpp:Plot::touchSection, src/engine/plotmicro.cpp, "#3652", "#3405", "#3564", src/engine/plots.h:Plot::readSections]
paths: [src/engine/fluid.cpp, src/engine/plots.cpp, src/engine/plotmicro.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: draft
---
`UpdatePartSnaps` (fluid.cpp, main thread) copies plot solid cells into per-section sets that classification jobs read; only changed sections are rebuilt.

- **Immutable once published:** job threads read them. Replace a set, never mutate it.
- **No micro bits:** `BuildPlotSnap` reads `pl.cells` only, and `Plot::microApply` does not move `Plot::version`, so a micro-only edit rebuilds nothing.
- **Section keys:** `Plot::markDirty` touches the cell's section and its six neighbours', deduplicated. One cell delivers 1 key if interior, 2 on a section face, 3 on an edge, 4 at a corner.
- **Full rebuild** of a plot when `readSections` reports a lost ring or delivers nothing (belt edits, adopt).

Tests: suites `PartSnaps` (fluid.cpp), `PlotSectionRing` (plots.cpp).
