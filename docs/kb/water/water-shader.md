---
id: water.water-shader
title: "The water shader: inputs, fluid kinds, current, foam, debug view"
kind: subsystem
area: water
topics: [rendering, shader, fluids]
sources: [resources/water.fs:main, resources/water.vs:main, src/engine/fluid.cpp:Fluid::BindKindUniforms, src/engine/world.cpp:Planetoid::drawTransparent, src/engine/object.cpp:Chunk::drawWater, src/engine/object.cpp:Chunk::uploadWater, src/engine/scene.cpp:BeginWaterStencil, src/engine/scene.h:water, src/engine/voxel.cpp:MeshChunkWater, "#361", "#423", "#677", "#695", "#1164", "#2493", "#3420", "#3446", resources/water_surface.vs, src/engine/fluid_render.cpp]
paths: [resources/water.fs, resources/water.vs, src/engine/fluid.cpp, src/engine/world.cpp, src/engine/object.cpp, src/engine/scene.cpp, src/engine/voxel.cpp, src/engine/swedbg.cpp, resources/water_surface.vs, src/engine/fluid_render.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
Two programs share `water.fs`: `water` (`water.vs`, the marched mesh) and `waterSurface` (`water_surface.vs`, the height
surface, loaded only with `Fluid::SurfaceDrawOn()`, i.e. `RAYLIBGAME_WATER_HF_DRAW`). Both are `HotShader`s in `scene.h`.

**Vertex attributes** (`Chunk::uploadWater` -> `water.vs`): position in chunk-local m; normal; `vertexTexCoord.x` = depth
to the floor in m (generated water: signed, negative under the shore, #423); `.y` = fluid kind, + 0.25 generated water,
+ 0.125 top surface the height surface also draws (#3453), + 16 under ground or a roof (#4881); `vertexColor` = current
(rgb * 2 - 1 = body-local direction, a * 4 = m/s, so at most 4 m/s).

**Uniforms:**
- `fluidColors[8]` (sRGB, a = opacity; kind 0 gets a = 0), `fluidGlows[8]`, `fluidDebug`: `Fluid::BindKindUniforms`.
- `sunOccluder` (w = 0: none) and the shadow uniforms: `Planetoid::drawTransparent`.
- `chunkTexOrigin`, `chunkClipMax`: `Chunk::drawWater`.
- `viewPos`, `sunDir`, `skyColor`, `fogColor`, `fogDensity`, `time` (game clock modulo 3600 s): `prepareWater` in
  `Scene::drawScene`.
- `ssrOn`, `ssrColor`, `ssrDepth` (units 16, 17), `ssrSize`, `ssrViewProj`: `bindWaterCopy` there; reverse-Z only,
  `RAYLIBGAME_WATER_SSR=0` turns it off.
- `thickOn`, `filmDrape`, `causticsOn`, `farCalm`: set in `drawScene`'s own block, not `prepareWater` (anchor
  `static const int filmDrape`). A new water uniform of this kind goes there.

**Fragment shader:** overlap and hand-over discards; ripples (wavelengths divide a 20 m wrap) carried by the current, with
streaks, crests and foam from about 1 m/s (at most 60%); speed faded where the interpolated direction is shorter than
0.6-0.95 (#2493); small waves (kind 0, to 80 m); Fresnel, sun glint, shadows; per-channel depth absorption; sky
reflection plus SSR (kind 0, from above, within 400 m); caustics (off unless `RAYLIBGAME_WATER_CAUSTICS=1`); shore foam
(`fragGen`, kind 0, depth under 0.4 m, to 90 m); fog; gamma 1/2.2.

**Other kinds** (`fluidColors[kind].a > 0`): kind colour lit by the sun, sky reflection, sheen on dark colours, harder
glint, `glow` emission; alpha = max(opacity, Fresnel). A new kind needs no shader change (`water.fluid-kinds`); at most 8.
Water's own colours are constants in `water.fs` (`deep`, `shallow`), not `resources/data/fluids.txt`.

**Debug view** (`RAYLIBGAME_FLUID_DEBUG=1` or `Fluid::SetDebugView`, #695): opaque, coloured by vertex speed on a log
scale (blue still, green 0.5, yellow 2, red 5 m/s), bands drifting downstream, no fog.

**Far water (#3448):** the glint widens where the normal changes across a pixel (variance capped at 0.3), and the
reflection blends to the mesh normal from 15 to 60 m (GUESS). `RAYLIBGAME_WATER_FAR_HIGHLIGHT=0` restores the old look.

**Film edge (#3420, #3446):** `thin = smoothstep(0, edgeFade, thick)` scales alpha; `edgeFade` is `kEdgeFade`, widened
under `filmDrape` to the thickness a pixel spans. `water/film-alpha` guards the visibility floor.

**Draw order:** chunks nearest first (`Planetoid::drawTransparent`), backface culling off, under `BeginWaterStencil` so
one water layer claims each pixel. With hand-over on (`RAYLIBGAME_WATER_HF_HANDOVER=1`), `hfMode` 1 holds back the
flagged surface, the grid draws it, and `hfMode` 2 draws what nothing claimed.

**Draws outside the chunk code** must set `chunkClipMax` huge (else fragments are discarded), `chunkTexOrigin` 0,
`sunOccluder` 0 and `hfMode` 0 (as `swedbg::Draw3D` does). It runs in `onDraw3D`, after `EndWaterStencil`.

**Changing it:** capture first (`water.fs` hot-reloads). Keep the mesher's encodings in step, pattern wavelengths dividing
20 m, and `fluidColors` indexes within 0-7.
