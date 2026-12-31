---
id: lighting.gotcha-perf-view-chunks-listed
title: "perf views: terrain chunks drawn far above chunks in view is not a culling gap"
kind: gotcha
area: lighting
topics: [performance, terrain, culling, scenarios]
sources: [tests/scenarios/perf_views.cpp:TerrainLoadMetrics, src/engine/world.cpp:Planetoid::draw, src/engine/world.cpp:Planetoid::drawDepthOnly]
paths: [src/engine/world.cpp, tests/scenarios/perf_views.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Symptom:** perf views report many more "terrain chunks drawn" than "terrain chunks in view".

**Cause:** "drawn" counts the meshed chunks of the body's whole `drawList`; "in view" is a cone through the screen corners. `Planetoid::draw` only lists arena chunks (`TerrainArena_Queue`); frustum and Hi-Z culling run on the GPU (chunk_cull.comp) in one multi-draw. `*ctx.drawCalls` also counts listed chunks.

**Real CPU cost:** one queue entry per listed chunk in the main pass, and again per shadow cascade in `drawDepthOnly` (which pre-culls against the light box's column).
