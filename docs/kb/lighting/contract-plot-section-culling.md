---
id: lighting.contract-plot-section-culling
title: "Plot section draw: frustum culling in draw() and drawDepth(), far-tile skip, glass via Translucent_Submit"
kind: contract
area: lighting
topics: [plots, culling, frustum, glass, rendering]
sources: [src/engine/plots.cpp:Plot::draw, src/engine/plots.cpp:Plot::drawDepth, src/engine/plots.h:PlotSphereInFrustum, src/engine/object.cpp:frustumCullingEnabled, src/engine/frustum.h:Frustum::sphereVisible, "#2581", "#3564"]
paths: [src/engine/plots.cpp, src/engine/plots.h, src/engine/plotfar.h, src/engine/object.cpp, src/engine/frustum.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Culling.** `Plot::draw` tests the plot's own bounds sphere, then each section and micro section, with `PlotSphereInFrustum` on `PlotSectionCentre(key)` through the plot's model, radius `kPlotSectionRadiusM` (src/engine/plots.h). The centre is computed before the per-section matrix, which is the cost. A null frustum culls nothing. Frustum only: plots.cpp never consults the Hi-Z pyramid (terrain.recipe-hiz-occlusion-consumer).

**Gate.** `frustumCullingEnabled` (src/engine/object.cpp) defaults to true; the "Frustum culling" debug checkbox (debugui.cpp) and `--nocull` (src/space/main.cpp) turn it off.

**drawDepth culls too** (#3564): the plot sphere, then each section, against the cascade's frustum. It draws opaque section meshes and each micro section at the LOD the last `Plot::draw` chose (near if none). Glass casts no sun shadow (#2581).

**Far tiles.** Opaque section meshes whose tile is in `Plot::farSkipTiles` are skipped in draw(); drawDepth() skips their sections and micro meshes; glass still submits at any distance (lighting.plot-far-tiles).

**Glass path.** Glass sections are not drawn inline: `Plot::draw` submits them through `Translucent_Submit`, keyed by `Vector3DistanceSqr(centre, eye)`, drawn in the later translucent flush (#2581). Each submitted glass section also counts once in litDraws.

**Stats.** `PlotStats` (src/engine/plots.h) counts litDraws, depthDraws, sectionBuilds, buildMs, farDraws, farTileDraws, farTileTris and byIdCalls. A win from culling sections shows in litDraws, depthDraws and frame time.
