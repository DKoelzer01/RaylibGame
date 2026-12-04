---
id: lighting.filemap-rendering
title: File map: rendering
kind: filemap
area: lighting
topics: [rendering, files]
sources: [src/engine/scene.h, src/engine/scenetarget.h, src/engine/skyphys.h, src/engine/locallights.h, src/engine/lightgrid.h, src/engine/translucent.h, src/engine/artdraw.h, src/engine/particles.h, src/engine/instancebatch.h, src/engine/gpucompute.h, src/engine/world.h]
paths: [src/engine/scene.cpp, src/engine/scenetarget.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
All under `src/engine/` unless a folder is given.

| file | holds |
|---|---|
| `scene.h`, `scene.cpp` | `Scene`, `HotShader`, `drawScene` (the frame), shadow cascades, `renderOrigin`, `RenderOriginScope`, `applyLightingShader`, the `onSubmitModels` / `onDraw3D` / `onDraw3DLate` hooks |
| `scenetarget.*` | the offscreen target: reverse-Z, HDR, exposure, tonemap, bloom, FXAA, Hi-Z, SSAO, contact shadows (shaders embedded as strings) |
| `skyphys.*` | sky LUTs and the haze table |
| `locallights.*` | point-light tiles; upload of the light-grid window |
| `lightgrid.*` | the 1 m static light grid (engine side) |
| `translucent.*` | the sorted translucent queue |
| `artdraw.*` | the art model queue, depth and lit draws |
| `particles.*` | the particle pool |
| `instancebatch.*` | `IB_Cube`, `IB_Cylinder`, `InstanceBatch_Flush`, `InstanceBatch_BindLighting`: instanced cubes and cylinders (machines, belts, avatars) |
| `gpucompute.*`, `shaderasync.cpp` | compute programs, program cache, async compiles |
| `world.h`, `world.cpp` | terrain streaming, `LodSettings`, `worldUpdate`, `WorldStats` |
| `worldtypes.h` | `Planetoid`: `toLocalD`, `localModel`, `chunkModel` |
| `voxel.cpp` | terrain meshing, baked sky light, LOD skirts (terrain area shares it) |
| `foliage.cpp`, `wind.cpp`, `ring.cpp` | trees and grass, wind texture, ring rocks and band |
| `rlights.h` | the 4 raylib-style lights (`MAX_LIGHTS`) |
| `object.h`, `terrainlayers.h` | `ChunkBatch::kLayersUnit` (11), `kTerrainDetailUnit` (12) |
| `src/space/main.cpp` | fills the draw hooks; reads some render switches |
| `src/space/artsubmit.cpp` | `ArtGame_Install`, the `onSubmitModels` body |
| `src/space/lightlevel.*` | game side of the light grid (sources, readout) |
| `src/space/machinemodels.*`, `spellfx.*`, `wardfx.*`, `weather.cpp`, `waterfalls.cpp` | game-side visuals (waterfalls.cpp holds the waterfall `HotShader`) |

**Texture units in use by the frame:** 0-10 raylib material maps (the terrain shader's shadow maps ride BRDF, HEIGHT and EMISSION), 6-7 shadow maps (foliage, parts, instances), 10 wind, 11 terrain layers, 12 terrain detail, 13-14 local lights, 15 sky haze, 16-17 water SSR, 18 light grid. Pick another unit for a new texture.

Water's own mesh and shader: `water.water-shader`, `water.water-mesh`.
