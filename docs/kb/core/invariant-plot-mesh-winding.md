---
id: core.invariant-plot-mesh-winding
title: Plot mesh winding: EmitPoly's render-space sign convention and the left-handed plot frame
kind: invariant
area: core
topics: [plots, meshes, winding]
sources: ["src/engine/plots.cpp:EmitPoly", "#932"]
paths: [src/engine/plots.cpp, src/engine/micromesh.cpp]
confidence: code-verified
status: draft
---
`EmitPoly` (src/engine/plots.cpp) fans a plot polygon so its winding faces n in render space. The plot frame (east, up, north = up x east) is LEFT-handed, which mirrors winding, so EmitPoly flips the fan when (poly1-poly0) x (poly2-poly0) . n > 0 in plot space: every emitted triangle winds clockwise about n in plot space (cross product . n <= 0), and the plot-to-render rotation (PlotSectionModel) turns that into the facing-n winding in render space. The micro meshes (src/engine/micromesh.cpp) follow the same plot-space convention (they swap two indices when cross . n > 0) and are drawn under the same PlotSectionModel. A new plot mesh drawn under that model matrix must therefore emit in plot space with the same sign convention; check winding in the space the vertices are emitted in (plot space), not in render space.
