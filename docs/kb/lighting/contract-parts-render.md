---
id: lighting.contract-parts-render
title: "Contract: parts mesh texcoords (sky burial) and the translucent uniform"
kind: contract
area: lighting
topics: [parts, shader, meshes]
sources: ["src/engine/plots.cpp", "resources/parts.fs", "#933", "#934"]
paths: [src/engine/plots.cpp, resources/parts.fs, src/engine/micromesh.h, src/engine/world.cpp]
confidence: code-verified
status: draft
---
**Sky-burial texcoords.** Part-mesh vertex texcoords are burial, not atlas coordinates: u = 1 - face sky share, v = 1 - micro cell sky share (micromesh.h: sky exposure 0..1, missing = 1; plots.cpp part build, #216). (0,0) = fully open sky, the brightest case: a dark part is not a texcoord bug - suspect normals, winding, lighting. The tile pattern rides in the vertex colour's alpha (PartPatternOf's id), not in the texcoords.

**The `translucent` uniform.** parts.fs: `uniform int translucent;` - 0 opaque, 1 glass (plots.cpp sets it around the glass draw), 2 mana field (world.cpp SubmitTranslucentGround). Set per item before that DrawMesh, reset to 0 after; GL default 0, so unset reads as opaque. parts.fs flips the normal only when `translucent != 0 && !gl_FrontFacing`. A wrongly wound OPAQUE surface is culled, not shaded dark: dark opaque faces mean normals or lighting, not winding. Complements lighting.translucent-queue.
