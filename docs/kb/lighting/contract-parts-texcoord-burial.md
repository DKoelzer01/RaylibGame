---
id: lighting.contract-parts-texcoord-burial
title: Part-mesh vertex texcoords are sky burial, not UVs: 0,0 reads as open sky
kind: contract
area: lighting
topics: [parts, mesh, texcoords, ambient-occlusion]
sources: [src/engine/plots.cpp, src/engine/micromesh.h, resources/parts.vs, resources/parts.fs, "#216", "#922"]
paths: [src/engine/plots.cpp, src/engine/micromesh.h, resources/parts.vs, resources/parts.fs]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**What the texcoords hold.** The opaque plot part meshes (`plots.cpp` `buildSection`; the micromesh) fill texcoords with per-vertex sky burial, not texture coordinates: u = 1 - face sky share, v = 1 - cell sky share (`plots.cpp` comment #216; face sky probed over its hemisphere, #922; micro cells carry sky exposure 0..1, missing = 1, `micromesh.h`).

**Shader use.** `parts.vs` turns texcoord x into `fragSky` (1 minus the clamped burial); `parts.fs` multiplies ambient by `fragSky` only - the sun term is untouched.

**All-zero texcoords.** All-zero texcoords read as fully open sky: NO ambient darkening from this term. "Far or merged buildings render dark" is never explained by zeroed texcoords; look at the shader's lighting/uniform path.

**Pattern selection.** Pattern selection rides in the vertex colour's alpha (pattern id, `plots.cpp` `PartPatternOf`; `parts.fs` decodes it), not in texcoords.

**Related.** The terrain sky term is separate: `lighting.sky-light-ambient`.
