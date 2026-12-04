---
id: art.switch-avatar-gltf
title: RAYLIBGAME_AVATAR_GLTF: a legacy static body for the code avatar, outside the art pipeline
kind: switch
area: art
topics: [env, avatar, legacy]
sources: [src/space/avatar.cpp:GltfReady, src/space/avatar.cpp:Avatar_Draw3D, src/space/avatar.cpp:Avatar_SubmitArt]
paths: [src/space/avatar.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
`RAYLIBGAME_AVATAR_GLTF=<path to a .gltf or .glb>` (read once with `getenv` in `GltfReady`; unset, empty or a
missing file = off, the default).

What it does: loads the file with raylib's `LoadModel` on the main thread, scales it to 1.7 m tall, and draws it,
static and unanimated, in place of the box body in `Avatar_Draw3D`.

How it relates to art: it uses none of the pipeline: no models.txt line, no `LoadArtModel` rules (PNG only, 512 px,
LFS pointer check), no skinning, no tint, no hot reload. `Avatar_Draw3D` reaches it only for an avatar that
`Avatar_SubmitArt` did not draw by its `.glb`, so with the LFS models loaded it rarely shows.

Who confirms: nobody; no test sets it (the name appears only in avatar.cpp and avatar.h). Do not build on it: a new avatar body is a models.txt line.
Removing it is not Art's to do unasked.
