---
id: lighting.gotcha-raylib-mesh-cpu-pointers
title: "raylib meshes: DrawMesh needs mesh.indices set, UnloadMesh frees the CPU arrays"
kind: gotcha
area: lighting
topics: [raylib, meshing, rendering]
sources: [src/engine/swedbg.cpp, "raylib rmodels.c DrawMesh, UnloadMesh", "#4339"]
paths: [src/engine/swedbg.cpp, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
`DrawMesh` draws indexed only if `mesh.indices != NULL`; otherwise it draws `vertexCount` vertices as plain triangles, with no error. `UnloadMesh` RL_FREEs `vertices`, `texcoords`, `normals`, `colors`, `tangents`, `texcoords2` and `indices`.

So a mesh whose CPU pointers alias caller-owned memory (`std::vector` `.data()`) keeps them set through `DrawMesh`, then nulls them right before `UnloadMesh` (src/engine/swedbg.cpp does this). Freeing vector memory corrupts the heap; nulling before the draw silently draws the wrong triangles.
