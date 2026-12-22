---
id: lighting.far-sphere
title: "Far spheres: how a distant planet or moon is drawn"
kind: subsystem
area: lighting
topics: [rendering, planets, lod]
sources: [src/engine/world.cpp:Planetoid::draw, src/engine/world.cpp:Planetoid::useFarSphere, src/engine/farsphere.h:FarSphere, src/engine/farsphere.cpp:SurfaceAlbedo]
paths: [src/engine/world.cpp, src/engine/farsphere.cpp, src/engine/farsphere.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
A planet or moon with a world profile gets a `FarSphere` at world generation: an equirectangular albedo map and an object-space normal map baked once on the worker threads from the terrain's height map and biome rules (`SurfaceAlbedo`), uploaded on the main thread by `FarSphere::ready()`.

`Planetoid::useFarSphere` is true only when the body has a FarSphere, `ctx.farShader` is set, the bake is uploaded (`isReady`), and the camera distance divided by the telescope zoom exceeds `kFarSphereRadii` (farsphere.h) body radii. `Planetoid::draw` then draws the sphere and returns: no plots and no chunks.

Otherwise the chunk path draws, and returns early when the draw list is empty, so a distant body whose bake is not ready can be missing rather than dark.

**Airless bodies:** the world file's `terrain airless` (resources/data/worlds/luna.txt) sets `PlanetField`'s moon flag, and `SurfaceAlbedo` then mixes the grey moon dust and rock colours, never black.

**Views:** tests/scenarios/visual_far_spheres.cpp, visual_far_seams.cpp. Lighting of far bodies: lighting.sky-light-ambient.
