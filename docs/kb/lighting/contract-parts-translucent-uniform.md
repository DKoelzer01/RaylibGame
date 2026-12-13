---
id: lighting.contract-parts-translucent-uniform
title: The parts shader `translucent` uniform: 0 opaque, 1 glass, 2 mana field
kind: contract
area: lighting
topics: [shaders, parts, translucent]
sources: [resources/parts.fs, src/engine/plots.cpp, src/engine/world.cpp:SubmitTranslucentGround, "#2581"]
paths: [resources/parts.fs, src/engine/plots.cpp, src/engine/world.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**The uniform.** `resources/parts.fs` declares `uniform int translucent`: 0 is the opaque pass, 1 is a glass pane drawn by the translucent queue (`plots.cpp`), 2 is a mana-field shell (`world.cpp` `SubmitTranslucentGround`; field mode adds a fresnel rim, glow, a slow pattern, and the `fieldFade` dissolve).

**Normal flip.** The shader flips the shading normal only when `translucent != 0` and the face is back-facing: the far side of a pane or field seen through its near side.

**Engine discipline.** The engine sets it per item just before that item's `DrawMesh` and resets it to 0 just after (glass: `plots.cpp`; field: `world.cpp`, which also resets `fieldFade`). It never stays set across passes; the translucent flush runs after the opaque passes.

**Default.** GL's default for the uniform is 0: an opaque draw path that never touches it reads 0, unaffected by the translucent queue.

**Culling, not darkness.** A wrongly wound OPAQUE surface is culled by back-face culling, not shaded dark: dark opaque faces mean the normal or the lighting, not the winding.

**Relation.** Complements `lighting.translucent-queue` (queue API); this is the shader-side signal.
