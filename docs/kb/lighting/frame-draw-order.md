---
id: lighting.frame-draw-order
title: The order of one drawn frame (Scene::drawScene)
kind: subsystem
area: lighting
topics: [rendering, frame, hooks, passes]
sources: [src/engine/scene.cpp:Scene::drawScene, src/space/main.cpp, src/space/artsubmit.cpp:ArtGame_Install, src/engine/instancebatch.cpp:InstanceBatch_Flush, src/engine/translucent.h, src/engine/artdraw.h, "#2454", "#2581", "#2130"]
paths: [src/engine/scene.cpp, src/space/main.cpp, src/space/artsubmit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
`Scene::drawScene` (src/engine/scene.cpp) draws one frame in this order:

1. Returns early when the scene is inactive or `Headless()`. Hot-reloads the nine scene shaders (`lighting.shader-hot-reload`).
2. Camera update; sun or moon as the directional light; the stepped shadow direction and the far cascade's centre; the sun light's colour (`lights[0]`).
3. `if (NoRender()) return;` (`RAYLIBGAME_SCENARIO_NO_RENDER=1`, #2130): nothing below runs.
4. `ArtDraw_BeginFrame()` then `onSubmitModels()`: art models are queued here, before the shadow pass, so they cast shadows.
5. Shadow pass: far, near, then the wide cascade (every `wideEvery` frames). Objects (terrain, parts) draw depth only into all three; trees and art models only into far and near.
6. Per-frame lighting uniforms (fog, ambient, lights); `SkyPhys_Update` (sky LUTs); the haze table bound on unit 15.
7. `SceneTarget_Begin` (offscreen, reverse-Z), `BeginMode3D`, contact-shadow and Hi-Z view set.
8. Star skybox, then the atmosphere dome (no depth writes).
9. `LocalLights_Upload` / `LocalLights_Bind`.
10. Far pass: bodies whose nearest surface is beyond 20 000 m (`kFarSplit`), their sea, the ring band (`drawFarExtra`). Without reverse-Z only: depth clears around it and a mid pass (split at 2000 m, `kNearSplit`).
11. Near: trees first, then `objects` (terrain), `rootObject.children`, `drawPassExtra` (ring rocks), grass.
12. Water SSR resolve (reverse-Z only), then the water pass. `SceneTarget_ResolveOpaque` blits what is in the scene target at that moment, so what steps 13-14 draw (entities, art models) is not in the water's reflections, and the water has already written depth in front of it (#4839).
13. `frameLighting`, `frameSun`, `frameAmbient`, `frameFog`, `frameFrustum` are set; `onDraw3D()` runs the game's draws (main.cpp): farm, animals, flares, machines, belts, avatars, `InstanceBatch_Flush`, belt icons, weather, waterfalls, particles (only when not late), dungeon traps, terrain tool, fishing, events, graves, claim borders, magic debug and sight, build tool, blueprint ghosts.
14. `ArtDraw_Flush(*this)`: the queued art models, lit.
15. `SceneTarget_ClearCoverage()` when translucent items are pending, then `Translucent_Flush()`: far to near.
16. `onDraw3DLate()`: `SpellFx_Draw3D`, `WardFx_Draw3D`, `Particles_Draw` when `Particles_DrawLate()` is true (the default).
17. `frameLighting` is cleared; `EndMode3D`; `SceneTarget_End()` (resolve, auto-exposure, tonemap) when the target was begun. UI is drawn after, by the game.

**Why it matters for a spec:** a new opaque game draw goes in `onDraw3D`; an art model goes through `onSubmitModels`; a blended surface goes through `Translucent_Submit`; an additive or depth-less effect that must sit over translucent surfaces goes in `onDraw3DLate` (`lighting.inv-draw-hooks`).

Lighting binders such as `InstanceBatch_BindLighting` work only between step 13 and the end of step 16.

**The instance batch is flushed once per frame**, in the middle of `onDraw3D`. An `IB_Cube` / `IB_Cylinder` queued after that call is not drawn this frame: it stays queued until the next flush (the next frame's, or the avatar preview's own flush in the UI, avatar.cpp). Put new instanced draws before `InstanceBatch_Flush` in the lambda.

Moving `InstanceBatch_Flush` earlier alone does not draw this frame's instances earlier: the `IB_Cube` / `IB_Cylinder` queuers run inside the `onDraw3D` draws, so whatever they queue after the moved flush waits for the next flush, one frame late. The queuers must move with it. `ArtDraw_Flush` differs: art models are queued before the shadow pass, so moving that flush is a real order change.

**Do not:** call `ArtDraw_Submit` from `onDraw3D` (too late for the shadow pass); put logic a headless test needs inside a draw (step 1 and step 3 skip it).
