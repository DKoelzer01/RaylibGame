---
id: terrain.gotcha-holes-may-be-culling
title: Missing terrain is often culling or streaming, not the mesh
kind: gotcha
area: terrain
areas: [terrain, rendering]
topics: [rendering, culling, seams, lod]
sources: [src/engine/scenetarget.cpp, "#910", "#1532", "#545", "#725"]
paths: [src/engine/scenetarget.cpp, src/engine/world.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Symptom: holes or slits in the terrain, "seams" between far LODs, a chunk that vanishes at some camera angles.

Closed cases and their real causes:
- #910: the sea wrote depth and the Hi-Z pyramid was built at the end of the frame, so seabed nodes were culled.
- #1532: Hi-Z occlusion culled a visible chunk beside a widened river.
- #545: "LOD seams" in mountains were whole nodes missing for a few frames in steady flight (streaming).
- #725: a test fault; the crack check counted open sky over a ridge.

What to do first: rerun with `RAYLIBGAME_HIZ=0` (occlusion culling off, read in `scenetarget.cpp`). If the hole
goes away it is a rendering issue, not density or meshing. If it stays, check whether it sits on a border between two
LOD levels (skirts, `terrain.chunk-meshing`) or on a same-level seam (`terrain.block-sampling`).
`visual/crack-check` and `visual/far-seams` measure cracks (`terrain.test-map-streaming`).
