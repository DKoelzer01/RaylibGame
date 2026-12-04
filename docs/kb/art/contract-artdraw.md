---
id: art.contract-artdraw
title: ArtDraw: what Art submits and what the renderer promises
kind: contract
area: art
areas: [art, lighting]
topics: [rendering, shadows, tint, skinning, viewmodel]
sources: [src/engine/artdraw.h, src/engine/artdraw.cpp:DrawAll, src/engine/artdraw.cpp:Upload, src/engine/artdraw.cpp:ArtDraw_Flush, src/engine/artdraw.cpp:ArtDraw_DrawNow, src/engine/artdraw.cpp:Add, src/engine/scene.cpp, resources/art.fs, "#2454", "#2511", "#2773"]
paths: [src/engine/artdraw.h, src/engine/artdraw.cpp, src/engine/scene.cpp, resources/art.fs, resources/art.vs, resources/art_depth.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Art owns `art::ArtModel` (CPU) and the submit calls; Lighting and Graphics own `src/engine/artdraw.cpp` and the
shaders `resources/art.vs`, `art.fs`, `art_depth.fs`.

**Frame order (scene.cpp):** `ArtDraw_BeginFrame()` empties the queue, then `Scene::onSubmitModels` runs (before the
shadow pass); `ArtDraw_DrawDepth` draws the queue into the near shadow cascades only (not the wide one);
`ArtDraw_Flush(scene)` draws it lit (sun, shadows, headlamp, ambient, fog, as the instance batch) and clears it.

**Art promises.**
- `ArtDraw_Submit(model, toRender, tint, pose)` only from `onSubmitModels`, main thread. `toRender` = model space to
  render space: `entry->placement()`, then the object transform, then the body's `localModel` relative to
  `world.renderOrigin` (the translation in doubles; see `src/space/machinemodels.cpp:SpotModel`).
- `pose` has one `Transform3` per node, or is null for the rest pose. A pose of the wrong size (from before a hot
  reload) is dropped to the rest pose by `Add`, not an error.
- Vertex layout is `art::Vertex` (40 bytes, static_assert).

**The renderer promises.**
- A GPU copy per model, remade when `ArtModel::generation` changes, freed when the model is no longer held.
- Frustum culling by `animBounds` (a bounding sphere); the caller does distance culling.
- `ArtTint`: up to four materials multiplied by a linear RGB (`add(materialIndex, r, g, b)`; index -1 is ignored);
  `emissive` scales every material's emissive; `glowMaterial`/`glowRgb` replace one material's emissive colour.
- Skinned meshes are skinned on the GPU from joint matrices (an SSBO at binding 20); a mirrored `toRender`
  (negative determinant) flips the front-face winding, so mirrors are safe.
- Textures: mips; nearest magnification when `Image::nearest`.
- `ArtDraw_DrawNow(model, toView, light, tint, pose)`: one model at once under the current camera, flat-lit, for the
  first-person viewmodel. Returns 1 when drawn.
- `ArtDraw_LastCount()`: instances drawn by the last flush, after culling (`art.gotcha-lastcount`).

**Limits today:** `Alpha::Blend` draws as an alpha test (`art.gotcha-blend-draws-as-mask`); no LOD (#2454 lists it
as open, with Lighting).
