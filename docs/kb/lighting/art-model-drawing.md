---
id: lighting.art-model-drawing
title: Art models: submit in onSubmitModels, drawn by ArtDraw
kind: subsystem
area: lighting
topics: [rendering, models, art, glb]
sources: [src/engine/artdraw.h:ArtDraw_Submit, src/space/artsubmit.cpp, src/engine/scene.cpp:Scene::drawScene, resources/data/models.txt, "#2454", "#2511", "#2773"]
paths: [src/engine/artdraw.cpp, src/engine/artdraw.h, src/space/artsubmit.cpp, resources/art.vs, resources/art.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Textured and skinned `.glb` models are drawn by the engine's art queue (#2454, src/engine/artdraw.*). The models and `resources/data/models.txt` belong to the Art session; the draw path belongs to Lighting.

**Flow each frame.**
1. `ArtDraw_BeginFrame()` clears the queue.
2. `Scene::onSubmitModels` runs. `ArtGame_Install(world, &gAvatars)` sets it to artsubmit.cpp's `Submit`: `art::ArtModels_Poll(GetTime())` (hot reload of model files), then `Machines_SubmitArt`, `Animals_SubmitArt`, `Avatar_SubmitArt`, `Projectiles_SubmitArt`.
3. Shadow pass: `ArtDraw_DrawDepth(viewProj)` for the near and far cascades.
4. After `onDraw3D`: `ArtDraw_Flush(Scene&)` draws them lit (art.vs + art.fs, which include `shadow.glsl` and `hemisphere.glsl`).

**Submitting.** `ArtDraw_Submit(model, toRender, tint, pose)`, only from inside `onSubmitModels`. `toRender` = the object's own transform, then the body's `localModel(anchor, world.renderOrigin)`. `ArtTint` carries up to 4 material tints, an `emissive` scale and `glowMaterial`/`glowRgb` (#2773).

**Other calls.** `ArtDraw_DrawNow(model, toView, light, tint, pose)` draws at once under the current camera with no sun, shadows or fog (the first-person viewmodel, #2511). `ArtDraw_LastCount()` (instances drawn by the last flush; frustum-culled ones not counted) and `ArtDraw_CachedModels()` are for tests.

**Model ids (models.txt `model <kind>:<name> <file>` lines):** `creature:<id>`, `part:<item>`, `proj:arrow`, `workpiece:<shape>`, `port:belt`, `port:pipe`, `port:cable`, `port:shaft`, `port:tuyere`. Other line kinds: `clip <state> <clip name>` and `attach <attached> <host> <adapter> x y z`. When a model is missing, the old code-drawn shape is used (e.g. `Projectiles_Draw` draws arrows only while `proj:arrow` is missing; `Machines_Draw3D` draws boxes and cylinders).

**Limits to know.**
- Art models are opaque. A translucent model material (the shade creature's ghost body) needs the translucent queue; that path for models is open work (`lighting.state`).
- Where a model scenario runs follows its tags (`lighting.test-map-where-tests-run`): the `visual/art-*` set is tagged `visual`, `art` and runs on the PC. On the runner `.glb` files arrive as Git LFS pointers (#2882), so a model scenario with a runner tag finds no model there (`visual/machine-states` is a known failure for this).

**Tests:** the `visual/art-*` scenarios (Art session's), e.g. `visual/art-model`, `visual/art-viewmodel`.

**Do not:** call `ArtDraw_Submit` from `onDraw3D` or a sim step; keep a `toRender` matrix from an earlier frame.
