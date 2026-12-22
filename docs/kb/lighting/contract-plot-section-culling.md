---
id: lighting.contract-plot-section-culling
title: "Plot section draw: frustum sphere culling in draw() only, none in drawDepth(), glass via Translucent_Submit"
kind: contract
area: lighting
topics: [plots, culling, frustum, glass, rendering]
sources: [src/engine/plots.cpp:Plot::draw, src/engine/plots.cpp:Plot::drawDepth, src/engine/object.cpp:frustumCullingEnabled, src/engine/frustum.h:Frustum::sphereVisible, "#2581", "#3564"]
paths: [src/engine/plots.cpp, src/engine/plots.h, src/engine/object.cpp, src/engine/frustum.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df p2-3893-cards-batch9
status: draft
---
**Culling in Plot::draw.** Three sphere tests, one per draw class - sections, the near micro meshes (microMeshes) and the far micro meshes (microFarMeshes) - each of the form `if (ctx.frustum && frustumCullingEnabled && !ctx.frustum->sphereVisible(centre, half * 1.7321f)) continue;`. centre = Vector3Transform({half, half, half}, model) from the section's model matrix (PlotSectionModel); half = kSectionCells * kCellSize * 0.5f; the radius half * 1.7321f is the cube half-diagonal (sqrt 3) written as a literal. Frustum::sphereVisible is in src/engine/frustum.h. It is frustum culling only: plots.cpp never consults the Hi-Z pyramid (see terrain.recipe-hiz-occlusion-consumer).

**Gate.** frustumCullingEnabled (src/engine/object.cpp, extern in object.h) defaults to true; the "Frustum culling" debug checkbox (debugui.cpp) and --nocull (src/space/main.cpp) turn it off.

**drawDepth culls nothing.** Plot::drawDepth (the sun shadow pass) draws every section that has an opaque mesh, plus each micro section's near mesh when the last Plot::draw chose LOD 0 for it and its far mesh when it chose LOD 1, with no frustum test, so shadow-pass cost does not shrink with view direction. Glass casts no sun shadow (#2581).

**Glass path.** Glass sections are not drawn inline: Plot::draw submits them through Translucent_Submit, keyed by Vector3DistanceSqr(centre, eye), drawn in the later translucent flush (#2581). Each submitted glass section also counts once in litDraws, though the draw itself runs later in the flush.

**Stats.** PlotStats (src/engine/plots.h) counts litDraws, depthDraws, sectionBuilds and buildMs. A win from culling sections shows in litDraws and frame time, not in depthDraws (#3564).
