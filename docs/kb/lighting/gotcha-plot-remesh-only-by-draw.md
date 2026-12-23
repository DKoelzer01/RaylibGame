---
id: lighting.gotcha-plot-remesh-only-by-draw
title: A plot remeshes only inside draw() - remeshAll() just marks sections dirty
kind: gotcha
area: lighting
topics: [plots, benches, meshing]
sources: ["src/engine/plots.h:Plot::remeshAll", "src/engine/plots.h:Plot::rebuildDirty", "#3244"]
paths: [src/engine/plots.h, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`Plot::remeshAll()` only marks every section dirty (#2452). The rebuild happens in `PlotSet::meshDirty` (from `Planetoid::draw`, a time budget a frame, nearest first, #5690; not in `Plot::draw` or
`drawDepth()`), or synchronously through the public `Plot::rebuildNow(field)` (src/engine/plots.h).
A bench or tool that times a plot remesh without a frame loop calls `remeshAll()` then `meshDirty()` (or `rebuildNow`) between
`BeginDrawing`/`EndDrawing`, and starts its timer after `BeginDrawing` so the GL context switch is not counted. The first
`draw()` after a burst of placements is a warm-up (it builds the section models and loads the parts tile atlas): do not
time it. A default `Shader{}` and a null-frustum `RenderContext{}` (no culling) are enough for a headless draw.
