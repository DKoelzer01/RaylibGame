---
id: lighting.sun-shadows
title: "Sun shadows: three cascades, snapped and held in the body's frame"
kind: subsystem
area: lighting
topics: [shadows, cascades, rendering, invariant, gotcha]
sources: [src/engine/scene.h:Scene::wideShadows, src/engine/scene.h:Scene::wideEvery, src/engine/scene.h:SetShadowCompare, src/engine/scene.cpp:Scene::drawScene, src/engine/scene.cpp:Scene::applyLightingShader, resources/shadow.glsl, resources/lighting.fs, "docs/notes/decisions.md Shadows 2026-11-12", "docs/notes/decisions.md Rulings 2026-11-23 Terrain cost", "#138", "#1120", "#1163", "#1610"]
paths: [src/engine/scene.cpp, src/engine/scene.h, resources/shadow.glsl, resources/lighting.fs, resources/depth.fs, resources/tree_depth.fs]
confidence: code-verified
supersedes: [lighting.gotcha-wide-every-flicker, lighting.inv-shadow-compare-samplers]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
The directional light (the sun, or the moon deep in twilight) casts through three shadow maps of 2048 x 2048 (`SHADOW_MAP_SIZE`). decisions.md (2026-11-12) and the comments in shadow.glsl and scene.cpp still say "two cascades"; the code has three.

| cascade | half extent | texel | drawn | casters |
|---|---|---|---|---|
| near (`shadowNear`, `shadowNearHalfExtent`) | 32 m | ~3 cm | every frame | terrain, parts, trees, art models |
| far (`shadowMap`, `shadowHalfExtent`) | 200 m | ~20 cm | every frame | the same |
| wide (`shadowWide`, `shadowWideHalfExtent`, #138) | 2000 m | ~2 m | every `wideEvery` frames (default 1) | terrain and parts only |

`sunDistance` is 500 m (near and far light camera); the wide one sits 4000 m back (`shadowWideDistance`). Trees draw through `treeDepth` (trees.vs + tree_depth.fs); art models through `ArtDraw_DrawDepth`. Grass casts no shadow by choice (decisions.md, 2026-11-12).

**Stability.** The shadow light direction is held in the ground body's frame and moved in steps of 0.12 degrees. Cascade centres snap to whole texels in absolute body-local doubles against a 256 m anchor (#1120), so shadows do not crawl while walking or flying. `RAYLIBGAME_SHADOW_ANCHOR_SNAP=1` gives the old snapping for A/B. `Scene::shadowProbe` sums sub-texel drift for tests.

**Lookup.** `resources/shadow.glsl` holds the near and far lookup (`sunShadowNormal`, `sunShadowSimple`: 2 x 2 hardware PCF, normal offset, slope bias; the near cascade blends into the far one over the last 8 % of its box), plus `localLights()`, `gridLight()` and `sunTint()`. It is included by lighting.fs, trees.fs, parts.fs, grass.fs, art.fs, water.fs, instanced.fs and particles.fs. The wide map is declared and read in lighting.fs only (`shadowMapWide`, `wideShadowOn`): only terrain receives wide shadows.

**Invariant: one depth range for near and far.** `shadowDepthRange` (shadow.glsl, used by `shadowCascade` to scale the metre bias) feeds both cascade calls in `sunShadowCascades`. scene.cpp `Scene::drawScene` sets it in exactly two places: on the lighting shader, and in the `setFoliageLighting` lambda (bound as `ctx.bindSunLighting` and `frameLighting`). Moving one cascade's light camera or clip means splitting the range per cascade, or the other's bias changes. The wide cascade has its own `shadowWide` uniform. The near and far light cameras sit 500 m (`sunDistance`) toward the sun, so casters beyond that are clipped (#4840, open).

**Sampler slots.** In the terrain shader the maps ride raylib material slots (`applyLightingShader`): `shadowMap` = BRDF, `shadowMapNear` = HEIGHT, `shadowMapWide` = EMISSION. Foliage, parts and `frameLighting` users get far and near on texture units 6 and 7. The wide lookup matrix is shifted by `renderOrigin - wideOrigin` because the origin can move between its renders.

**Invariant: compare samplers.** The maps are depth textures with hardware compare (linear filter). Shader code reads them only as `sampler2DShadow`, through shadow.glsl's functions; a new lit shader includes shadow.glsl and does not declare its own shadow samplers. Compare mode belongs to the texture: read through a plain `sampler2D` the result is undefined and differs per GPU vendor (shadows vanish, or everything is shadowed, on one driver only). A debug preview that wants raw depth calls `SetShadowCompare(id, false)` and restores it after (the F3 preview in `drawScene` does).

**Gotcha: do not amortise a cascade (#1163).** With the wide cascade rendered every 4th frame, distant terrain shadows switched on and off in flight, when alt-tabbed and at higher time scales: between renders the map is stale while the origin and sun move. `wideEvery` is 1; `RAYLIBGAME_WIDE_EVERY=N` exists only for A/B. The user also dropped caching the far cascade (2026-11-23, #1610 item 3): at most 0.3 ms saved. Proposing either again needs a body-local, drift-free design and a flight capture.

**Switches:** `RAYLIBGAME_WIDE_SHADOWS=0` (default on), `RAYLIBGAME_WIDE_EVERY=N`, `RAYLIBGAME_SHADOW_ANCHOR_SNAP=1`.
