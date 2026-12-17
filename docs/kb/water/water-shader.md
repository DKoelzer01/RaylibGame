---
id: water.water-shader
title: "The water shader: inputs, fluid kinds, current, foam, debug view"
kind: subsystem
area: water
topics: [rendering, shader, fluids]
sources: [resources/water.fs:main, resources/water.vs:main, src/engine/fluid.cpp:Fluid::BindKindUniforms, src/engine/world.cpp:Planetoid::drawTransparent, src/engine/object.cpp:Chunk::drawWater, src/engine/object.cpp:Chunk::uploadWater, src/engine/scene.cpp:BeginWaterStencil, src/engine/scene.h:water, src/engine/voxel.cpp:MeshChunkWater, "#361", "#423", "#677", "#695", "#1164", "#2493", "#3420", "#3446"]
paths: [resources/water.fs, resources/water.vs, src/engine/fluid.cpp, src/engine/world.cpp, src/engine/object.cpp, src/engine/scene.cpp, src/engine/voxel.cpp, src/engine/swedbg.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kb-cards-water-batch2-3893c
status: draft
---
One shader pair draws every fluid surface: `resources/water.vs` + `resources/water.fs` (a `HotShader` named `water`
in scene.h). The mesh comes from `water.mesh-chunk-water`.

**Vertex attributes** (`Chunk::uploadWater` -> water.vs):
- `vertexPosition`: chunk-local metres. `vertexNormal`.
- `vertexTexCoord`: x = depth to the floor in m (generated water: signed, negative under the shore, #423); y = fluid
  kind, + 0.25 on undisturbed generated water, + 0.125 on a top surface the height surface also draws (#3453; the
  mesher adds both, voxel.cpp:4873-4874). The vertex shader takes `int(y + 0.5)` as `fragKind` (flat) and decodes the
  fraction in eighths: `eighths = int(fract(y) * 8.0 + 0.5)` (water.vs:32), `fragGen` is `(eighths & 2) != 0` and
  `fragHF` is `(eighths & 1) != 0` (water.vs:33-34); the source comment calls the two flags bit 1 and bit 0
  (water.vs:31).
- `vertexColor`: the current; rgb * 2 - 1 = body-local direction, a * 4 = speed in m/s (so at most 4 m/s).

**Uniforms and who sets them:**
- `fluidColors[8]` (sRGB colour, a = opacity; kind 0 gets a = 0), `fluidGlows[8]`, `fluidDebug`:
  `Fluid::BindKindUniforms`, called from `Planetoid::drawTransparent`.
- `sunOccluder` (planet centre and radius; w = 0: none): `Planetoid::drawTransparent`. Shadow uniforms of
  `shadow.glsl`: `ctx.bindSunLighting` there.
- `chunkTexOrigin` (chunk origin wrapped to the texture repeat), `chunkClipMax` (overlap clip): `Chunk::drawWater`.
- `viewPos`, `sunDir`, `skyColor`, `fogColor`, `fogDensity`, `time` (the game clock modulo 3600 s): the scene's draw,
  its `prepareWater` lambda in scene.cpp.
- `ssrOn`, `ssrColor`, `ssrDepth` (texture units 16, 17), `ssrSize`, `ssrViewProj`: scene.cpp before the transparent
  pass; on only with reverse-Z; `RAYLIBGAME_WATER_SSR=0` turns it off.
- `mvp`, `matModel`, and the uniforms of `skyphys_haze.glsl`: setters not checked (unverified).

**What the fragment shader does, in order:** discards past `chunkClipMax`; ripples (sines whose wavelengths divide a
20 m wrap); the current advects the ripples and adds streaks, crests and, from about 1 m/s, foam (at most 60%); speed
is faded where the interpolated direction is shorter than 0.6-0.95 (vertices disagree, #2493); small waves (kind 0,
out to 80 m); Fresnel, sun glint, planet shadow and shadow map; depth absorption per channel sets colour and alpha;
sky reflection, plus screen-space reflection for kind 0 from above within 400 m; shore foam where `fragGen` is set,
kind 0, depth under about 0.4 m, out to 90 m; fog; output is gamma-encoded (power 1/2.2).

**Other kinds.** If `fluidColors[kind].a > 0` the water colour is replaced: the kind's colour lit by the sun, a sky
reflection at grazing angles, a faint rainbow sheen on dark colours (oil), a harder glint, and `glow` as emission
(lava); alpha = max(opacity, Fresnel). Waves, reflections of the scene and shore foam are water only. A new kind needs
no shader change: its colour, opacity and glow come from the kind data (`water.fluid-kinds`). At most 8 kinds.

**Debug view** (`fluidDebug` != 0; `RAYLIBGAME_FLUID_DEBUG=1` or `Fluid::SetDebugView`, #695): opaque, coloured by
speed on a log scale (still deep blue, 0.5 m/s green, 2 m/s yellow, 5 m/s and more red), bands across the current
2 a metre drifting downstream; no fog. It reads the vertex speed, so it tops out at 4 m/s, just short of full red.

**Drawing order** (`Planetoid::drawTransparent`, scene.cpp): after everything opaque, chunks nearest first, backface
culling off (seen for the far-body pass; the near pass was not read), under a stencil that lets one water layer claim each pixel (`BeginWaterStencil`), so overlapping
level-of-detail copies do not blend twice.

**The height surface's hand-over (#3453).** With `RAYLIBGAME_WATER_HF_DRAW` the flagged top surfaces are also drawn as
the height surface's grid (`water.switch-water-hf-draw`). The two vertex shaders hand the flags over separately:
`resources/water_surface.vs` (the grid) outputs `fragNormal`, `fragDepth` and the rest, and `fragHF = 0.0`
(water_surface.vs:310; its comment at :60: the grid gives way to the marched mesh's flagged triangles) - it builds no
hand-over flag. `hfMode` is a `water.fs` uniform (water.fs:15; 0 all of it, 1 holds the flagged surface back - the grid
draws it, first claim wins; 2 only that surface, the pass for pixels nothing claimed), set per pass by the draw code
(`Chunk::drawWater`, object.cpp:322-331, via `ctx.waterHandLoc`; the far pass at world.cpp:804), and water.fs discards
on it against `fragHF` (water.fs:140-141). The marched mesh (water.vs) carries its flags in `vertexTexCoord.y` (the
+ 0.125 above), which water.vs decodes as `fragHF`.

**Do not change without a capture** (the `capture` skill; water.fs hot-reloads): any constant here. Keep in step with
the mesher: the + 0.25 generated flag (a kind stays a whole number, the flag under 0.5), the speed / 4 encoding, the
signed depth. Keep pattern wavelengths dividing the 20 m wrap or chunk borders show seams. Do not index `fluidColors`
past 7.

Far-water calming (#3448, PR #3512): `resources/water.fs` widens the sun glint where the normal changes across a pixel
(dFdx/dFdy of n, Toksvig-style; exponent 800 kept for calm water, variance capped at 0.3), and the reflection uses the
mesh's own normal blended in from 15 m to fully at 60 m (smoothstep; the distances and cap are GUESS values) instead of the
rippled one. `scene.cpp` sets the `farCalm` uniform. `RAYLIBGAME_WATER_FAR_HIGHLIGHT=0` restores the old shading (A/B);
default on. Not captured: the wide lobe with the sun in the reflection direction, shimmer across frames, lakes.

Film opacity ramp (#3420, #3446): `thin = smoothstep(0.0, edgeFade, thick)` (water.fs) is the only lever between water thickness and on-screen opacity - `thin` is consumed at exactly one line, `alpha = max(alpha, kWetAlpha * wet) * thin`. `edgeFade` starts at `kEdgeFade` and widens to the thickness one pixel spans when `filmDrape` (RAYLIBGAME_WATER_FILM_DRAPE=1) is set. Naively widening it (a linear ramp over a few cm) makes a 5 mm film several times more transparent - it worsens "thin films show the floor" and breaks the `water/film-alpha` scenario's visibility floor (tests/scenarios/water_film_alpha.cpp). A widening ramp must be concave (e.g. `pow(smoothstep, 0.2)`) so a millimetre film keeps at least the old `kEdgeFade` share; `pow(0, c) = 0` keeps the sheet edge fading to nothing.

Where the water-specific uniforms are wired: the thickOn / filmDrape statics and their SetShaderValue block (thicknessAllowed included) sit in Scene::drawScene's own body in scene.cpp - anchor: `static const int filmDrape = EnvFlag("RAYLIBGAME_WATER_FILM_DRAPE")` - not inside the prepareWater lambda. New water uniforms follow the same pattern: EnvFlag static + SetShaderValue in that block (#3420). Pin the insertion by that anchor text, never by line number.

## Standalone draws (#4339 slice 1)
Any draw through the water material outside the chunk-batch code must set the per-draw water uniforms itself, or fragments vanish: chunkClipMax to a huge value (the noClip {1e9,1e9,1e9} of waterhf.cpp:426-427 — water.fs:139 discards every fragment whose fragChunkPos, the vertexPosition of water.vs:28, exceeds chunkClipMax, and debug quads are grid-local metres), chunkTexOrigin {0,0,0}, sunOccluder {0,0,0,0} (w = 0: no occluder) and hfMode 0 (1 holds back the heightfield top surface, worldtypes.h:78). swedbg::Draw3D (src/engine/swedbg.cpp, #4339) is the first such draw. Also: the Scene onDraw3D callback runs after EndWaterStencil (scene.cpp:1292 vs the onDraw3D call at scene.cpp:1322), so the water stencil is inactive inside it.
