---
id: lighting.local-lights
title: "Local point lights: the per-frame list and the tile textures"
kind: subsystem
area: lighting
topics: [lights, forward-plus, rendering]
sources: [src/engine/locallights.h:LocalLights_Upload, src/engine/locallights.h:LocalLight, src/engine/locallights.cpp:LocalLights_Upload, src/engine/scene.cpp:Scene::drawScene, src/space/main.cpp, resources/shadow.glsl, src/space/projectiles.h:Projectiles_AddLights, src/space/spellfx.h:SpellFx_AddLights, "#139"]
paths: [src/engine/locallights.cpp, src/engine/locallights.h, resources/shadow.glsl, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Moving and held lights are point lights culled into screen tiles (#139, src/engine/locallights.*).

**Data.** `LocalLight {position (render space), range (m, light is zero there), color (linear 0..1), intensity}`. `Scene::localLights` is refilled every frame. Tiles are 16 px (`kLightTileSize`) with up to 15 lights each (`kLightsPerTile`).

**Which lights are used.** `LocalLights_Upload` keeps lights with intensity > 0 whose sphere comes within 120 m of the camera (distance minus range), sorts them nearest first and keeps the first 128 (`kMaxLocalLights`). So beyond 128 the farthest are dropped, silently; `LocalLights_Count()` reports how many were uploaded and `LocalLights_MaxPerTile()` the busiest tile.

**Flow each frame.** While the game runs, main.cpp fills the list in one line: `Ambience_GatherLights`, then `Events_AddLights`, `Animals_AddLights`, `SpellFx_AddLights`, `Projectiles_AddLights` (bolt-look shots). `drawScene` then calls `LocalLights_Upload(localLights, camera.position)` once the view and projection are set, and `LocalLights_Bind(shader)` for the lit shaders (the foliage/parts binder and `frameLighting` call it too). The data rides two textures, not SSBOs, because world shaders stay `#version 330`: units 13 and 14, uniforms `localLightTex`, `localTileTex`, `localTileInfo`. The GLSL side is `localLights(p, n)` in `shadow.glsl`.

**Upload cost.** `LocalLights_Upload` rebuilds the tile array on the CPU (16 ints per tile) and uploads the light and tile textures every frame while any light is within 120 m: about 0.5 MB at 1080p, 2 MB at 4K. It returns early only when no light was near on this and the previous call and the tile count is unchanged (#4850, open).

**The other light paths.**
- `MAX_LIGHTS` 4 raylib-style lights (rlights.h): index 0 the sun (or moon), 1 the headlamp spot, 2 a dim warm point light at the camera while the inventory is open (6 m range), 3 the held torch (set in main.cpp).
- Static lights (placed torches, lamps, flares at rest) go through the light grid, not this list: `lighting.light-grid`. `LocalLights_UploadGrid` uploads the grid window on unit 18, and `LocalLights_Bind` sets its uniforms too.

**Switch:** `RAYLIBGAME_LOCAL_LIGHTS=0` (first character `0`): the list is emptied before upload.

**Adding a light source:** append a `LocalLight` in render space during the frame (convert from body-local with the body and `world.renderOrigin` at that moment), from an `_AddLights`-style function called in main.cpp's line after `Ambience_GatherLights`. A light that never moves belongs in the grid instead.

**Do not:** keep a `LocalLight` across frames (its position is render space and goes stale when the origin moves); rely on a far light when a scene can hold more than 128.

**Tests (PC only by their tags):** `visual/lamps`, `visual/torch` (asserts not read), `visual/spellfx` (one spell light is uploaded, `LocalLights_Count() > 0`, and brightens the ground by over 4 of 255; it runs out after 3 s).
