---
id: lighting.gotcha-face-orders-differ
title: plots.cpp and micromesh.h order the six cube faces differently
kind: gotcha
area: lighting
topics: [plots, micromesh, meshing]
sources: ["src/engine/plots.cpp", "src/engine/micromesh.h", "#308"]
paths: [src/engine/plots.cpp, src/engine/micromesh.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
Two face orders coexist. plots.cpp kFaceN/kFaceD: 0 -x, 1 +x, 2 -y, 3 +y, 4 -z, 5 +z. The micromesh.h comment: 0 +x, 1 -x, 2 +y, 3 -y, 4 +z, 5 -z. Copying a face index between them silently draws the wrong face. The u,v convention is shared (face axis x: u=y v=z; y: u=z v=x; z: u=x v=y) and a face plane sits on the far side of its bit: a +x face at x+1, a -x face at x (micromesh.h).
