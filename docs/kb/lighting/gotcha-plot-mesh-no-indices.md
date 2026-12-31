---
id: lighting.gotcha-plot-mesh-no-indices
title: Plot micro-mesh uploads pass no indices; static meshes do
kind: gotcha
area: lighting
topics: [plots, meshing, rendering]
sources: ["src/engine/plots.cpp:Plot::updateMicro", "src/engine/object.cpp", "#410"]
paths: [src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
The upload lambdas in Plot::updateMicro and buildSection (src/engine/plots.cpp) fill vertexCount, triangleCount, vertices, normals, colors and texcoords and call UploadMesh with no index buffer; DrawMesh then draws vertexCount vertices as plain triangles (lighting.gotcha-raylib-mesh-cpu-pointers). Static meshes do fill indices: Object copies them into the raylib mesh (src/engine/object.cpp) and ArtDraw builds the IBO from them (src/engine/artdraw.cpp). A bench that counts triangles from indices sees zero for plot sections.
