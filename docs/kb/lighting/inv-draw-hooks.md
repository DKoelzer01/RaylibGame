---
id: lighting.inv-draw-hooks
title: Each kind of draw has one hook (and #2822 is not a reason to doubt onDraw3D)
kind: invariant
area: lighting
topics: [rendering, hooks, frame, deadend]
sources: [src/engine/scene.cpp:Scene::drawScene, src/engine/scene.h:Scene::onDraw3DLate, src/space/main.cpp, src/engine/artdraw.h:ArtDraw_Submit, src/engine/instancebatch.h:InstanceBatch_Flush, src/engine/translucent.h:Translucent_Submit, "#2822"]
paths: [src/engine/scene.cpp, src/engine/scene.h, src/space/main.cpp, src/space/artsubmit.cpp]
confidence: code-verified
supersedes: [lighting.deadend-ondraw3d-invisible]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Invariant:** game drawing happens only from the scene's hooks, each for one purpose:

- `Scene::onSubmitModels`: `ArtDraw_Submit` (before the shadow pass).
- `Scene::onDraw3D`: opaque, depth-writing draws; `IB_Cube` / `IB_Cylinder` before `InstanceBatch_Flush(world)`; `Translucent_Submit` for blended surfaces.
- `Scene::onDraw3DLate`: additive or depth-less effects that must sit over translucent surfaces (`SpellFx_Draw3D`, `WardFx_Draw3D`, late particles).

**Why:** the frame's order is fixed (`lighting.frame-draw-order`); `frameLighting` exists only across these two hooks.

**If broken:** a model casts no shadow; an instanced shape misses the frame; a glow vanishes behind glass; a draw outside the hooks has no lighting.

**Dead end (#2822, open, `needs repro`):** "depth-less draws in `onDraw3D` never reach the screen" was not reproduced (2026-11-30): test draws at three places in `onDraw3D` all showed; the first disc probably sat under the ground. Between the hooks only `ArtDraw_Flush` and `Translucent_Flush` run; nothing clears colour. Do not re-investigate without a new repro. The area session recommends closing it; closing is the user's.

**In a spec:** name the hook and where in main.cpp's lambda the call goes.
