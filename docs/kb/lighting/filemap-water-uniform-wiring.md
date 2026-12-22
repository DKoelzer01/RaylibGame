---
id: lighting.filemap-water-uniform-wiring
title: "File map: where scene.cpp sets the water shader's uniforms - prepareWater, bindWaterCopy and a block before the transparent pass"
kind: filemap
area: lighting
topics: [shaders, water, scene, uniforms]
sources: [src/engine/scene.cpp:Scene::drawScene, src/engine/scene.cpp:WaterLocsFor, src/engine/scene.cpp:UniformGateSet, "#3420", "#3446", "#3448"]
paths: [src/engine/scene.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Three places.** `Scene::drawScene` sets the water programs' uniforms in three places: the `prepareWater` lambda, the `bindWaterCopy` lambda, and a plain block (not a lambda) just before the "Transparent pass (sea surfaces)" comment.

**prepareWater.** Loops over both water programs (`water.shader`, `waterSurface.shader`; skip id == 0) and uploads viewPos, sunDir, skyColor, fogColor, fogDensity, time (game clock modulo 3600 s) every frame, then sets the material pointers and the chunkTexOrigin, chunkClipMax, sunOccluder, hfMode locations. Locations come from `WaterLocsFor`, cached per program id and hot-reload generation.

**The switches.** `ssrOn` and the SSR texture units, size and matrix are set by the `bindWaterCopy` lambda, called before the far sea (when a far body draws water) and again in the block before the transparent pass. That block (anchor: the `static const int filmDrape` declaration) sets farCalm, thickOn, filmDrape, causticsOn. The int switches (ssrOn too) upload only when the value changes (`UniformGateSet`), so a second writer of one of them elsewhere would not be overwritten next frame: keep each set in this one place.

**Wrong anchor.** A spec naming `prepareWater` as the insertion point for a new water uniform int is wrong. New switch pattern: one EnvFlag/EnvFlagOr static next to the `filmDrape` declaration, a location and a -1 sentinel in `WaterLocs`, one gated SetShaderValue next to its siblings, same block.

**Pinning.** Pin insertion points by quoting these anchor lines, not line numbers (they move with every merge). Uniform-by-uniform: `water.water-shader`.
