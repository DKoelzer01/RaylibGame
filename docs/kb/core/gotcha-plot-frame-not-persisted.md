---
id: core.gotcha-plot-frame-not-persisted
title: PlotSet save does not persist the plot frame; load and createAt recompute it from the origin
kind: gotcha
area: core
topics: [saves, plots, frames]
sources: ["src/engine/plots.cpp:PlotSet::save", "src/engine/plots.cpp:PlotSet::load", "src/engine/plots.cpp:PlotSet::createAt", src/engine/plotfar.cpp, "#1771"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-core-triage-3893e
status: draft
---
`PlotSet::save` (src/engine/plots.cpp) writes one line per plot: id, origin, part count, fuel. The frame (up, east, north) is rebuilt on load, not read. Both `PlotSet::load` and `PlotSet::createAt` rebuild the frame from the origin alone with the cardinal formula: up = normalize(origin), east = (0,1,0) x up with the fallback (1,0,0) when its length is under 0.1, north = up x east (the left-handed convention, src/engine/plotfar.cpp). Consequence: a plot whose frame is not the cardinal one comes back with the cardinal frame, so its cell-to-body transform changes on reload. Persisting a frame needs a new rung on the tag ladder (core.gotcha-plot-save-tags) and exact float precision for the byte-identical save-load-save roundtrip: the saved origin is written with %.4f, so a frame recomputed from the loaded origin differs from the creation-time one.
