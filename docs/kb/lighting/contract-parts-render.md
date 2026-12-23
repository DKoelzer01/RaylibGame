---
id: lighting.contract-parts-render
title: "Contract: parts mesh texcoords (sky burial) and the translucent uniform"
kind: contract
area: lighting
topics: [parts, shader, meshes]
sources: ["src/engine/plots.cpp", "resources/parts.fs", "#933", "#934"]
paths: [src/engine/plots.cpp, resources/parts.fs, src/engine/micromesh.h, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Sky-burial texcoords.** Part-mesh vertex texcoords are burial, not atlas coordinates: u = 1 - the face's sky share (ambient), v = 1 - the cell's sky share (sun); parts.vs reads them as fragSky = 1 - u, fragShut = step(1.5, v), fragSun = 1 - (v - 2 * fragShut), and a mesh without them reads 0 = open (plots.cpp part build, #216; micro meshes carry the same pair from micromesh.h's per-cell sky exposure 0..1, missing = 1). v also carries a sun-shut flag: +2 on cells that Minimal shadows give no direct sun (#4881, `fragShut` in parts.vs). (0,0) = fully open sky, the brightest case, so a dark part is not a texcoord bug on its own. The tile pattern rides in the vertex colour's alpha (PartPatternOf's id), not in the texcoords.

**The `translucent` uniform.** parts.fs: `uniform int translucent;` - 0 opaque, 1 glass (plots.cpp sets it around the glass draw), 2 mana field (world.cpp SubmitTranslucentGround). Set per item before that DrawMesh, reset to 0 after; GL default 0, so unset reads as opaque. parts.fs flips the normal only when `translucent != 0 && !gl_FrontFacing`. Complements lighting.translucent-queue.

**Part colour and tint.** Static part meshes bake colour into vertex rgb (`PlotCellColor` in src/engine/plots.cpp, shared by buildSection and the far snapshot): the build material colour for shapes, else `PartColor(type)`, then tier and gate adjustments and `Part::tint` as a darkening factor (`PartTintFactor`, #3726); alpha is the pattern id. So a per-part rgb change fits the existing vertex colour. Parts drawn by an art model (`gPartArtModelOf`) are skipped by the mesher, so mesher-side colour never reaches them; micro cells are coloured by build material, not part tint.
