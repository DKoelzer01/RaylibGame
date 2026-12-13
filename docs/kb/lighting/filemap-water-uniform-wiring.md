---
id: lighting.filemap-water-uniform-wiring
title: "File map: where scene.cpp sets the water shader's uniforms - two nested lambdas"
kind: filemap
area: lighting
topics: [shaders, water, scene, uniforms]
sources: [src/engine/scene.cpp:Scene::drawScene, "#3420", "#3446", "#3448"]
paths: [src/engine/scene.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**Two lambdas.** `Scene::drawScene` sets the water programs' uniforms in two nested lambdas, not one.

**prepareWater.** Loops over both water programs (`water.shader`, `waterSurface.shader`; skip id == 0), sets the shared per-frame uniforms viewPos, sunDir, skyColor, fogColor, fogDensity, time (game clock modulo 3600 s), then caches material pointers and the chunkTexOrigin, chunkClipMax, sunOccluder, hfMode locations.

**The int switches.** They live in a second nested block just before the transparent pass (anchor: the `static const int filmDrape` declaration): static env constants read once (ssrAllowed, thickOn, filmDrape, farCalm), pushing ssrOn, farCalm, thickOn, filmDrape to both programs, plus SSR texture units and matrices when SSR is on.

**Wrong anchor.** A spec naming `prepareWater` as the insertion point for a new water uniform int is wrong. New switch pattern: one EnvFlag/EnvFlagOr static next to the `filmDrape` declaration, one SetShaderValue next to its siblings, same scope.

**Pinning.** Pin insertion points by quoting these anchor lines, not line numbers (they move with every merge). Uniform-by-uniform: `water.water-shader`.
