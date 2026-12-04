---
id: terrain.deadend-overlap-clip-removal
title: Cliff slits: removing the overlap clip made it worse
kind: deadend
area: terrain
topics: [seams, lod, rendering]
sources: ["#2152", "#2370", src/engine/voxel.cpp:AddLodSkirts]
paths: [src/engine/voxel.cpp, src/engine/world.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Symptom (#2152, open): sky-coloured cracks in a cliff face, varying between runs.

Tried: removing the overlap clip toward same-level neighbours (chunks overlap one cell toward +x/+y/+z and the
overlap is clipped). Result: the slits went, but a sky lens and green holes appeared. Reverted.

What did help:
- the block grid's origin from the global index instead of the block's own float minimum (neighbours had
  interpolated shared samples up to 0.1 m apart on cliffs; `terrain.block-sampling`);
- LOD skirts for gaps between levels (issue #2370, merged in PR #2384; `terrain.chunk-meshing`).

Open point: no reproduction since the bake cache fix; the earlier slit runs "had probably run without the erosion
bake" (a different world). So a crack report needs the bake state of the run (the log's bake line) before anyone
works on it.

Do not touch the overlap clip to fix a crack.
