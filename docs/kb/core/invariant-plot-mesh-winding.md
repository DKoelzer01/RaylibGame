---
id: core.invariant-plot-mesh-winding
title: Plot mesh winding: EmitPoly's render-space sign convention and the left-handed plot frame
kind: invariant
area: core
topics: [plots, meshes, winding]
sources: ["src/engine/plots.cpp:EmitPoly", "#932"]
paths: [src/engine/plots.cpp]
confidence: code-verified
status: draft
---
`EmitPoly` (src/engine/plots.cpp) fans a plot polygon so its winding faces n in render space. The plot frame (east, up, north = up x east) is LEFT-handed, which mirrors winding, so EmitPoly flips the fan when (poly1-poly0) x (poly2-poly0) . n > 0 in plot space; the net effect is that every emitted triangle satisfies (e1 x e2) . n > 0 in RENDER space. Consequence for any new plot mesh that emits vertices already in body-local axes (no plot-frame rotation in its model matrix): it must emit with the same sign convention in body space, (e1 x e2) . nb > 0 with nb the face normal rotated into body space. A mismatch does not shrink the building: back-face culling hides the outward shell and the viewer sees the inner walls, lit by normals pointing away - a dark shell. When checking winding, compare conventions in the space the model matrix maps to, not in plot space.
