---
id: lighting.gotcha-micromesh-merge-per-slice
title: MicroMesh_Build merges faces per (material, face, slice), never across slices
kind: gotcha
area: lighting
topics: [micromesh, meshing, plots]
sources: ["src/engine/micromesh.cpp:MicroMesh_Build", "#3405", "#311"]
paths: [src/engine/micromesh.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
MicroMesh_Build (src/engine/micromesh.cpp, greedy merge from #3405) groups exposed faces per layer/material, per face direction, per slice along that face's axis, and merges runs inside one slice only: the corner vertex of a run at slice s sits at sl+1 when s is greater than 0, else at sl. Merging across a slice boundary or across materials corrupts the quad grid (overlapping or dropped faces), because each slice keeps its own bit grid g[v]. Any new mesher that batches faces must keep the same (material, face, slice) grouping.
