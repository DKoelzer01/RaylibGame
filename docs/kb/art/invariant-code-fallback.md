---
id: art.invariant-code-fallback
title: An object without a loaded .glb draws its code model, always
kind: invariant
area: art
topics: [fallback, models-txt, lfs, hot-reload]
sources: [src/engine/artregistry.cpp:ArtModelFor, src/engine/artregistry.cpp:ArtModels_Poll, src/engine/artmodel.cpp:LoadArtModel, src/engine/plots.cpp, "decisions.md 2026-11-29 Art overhaul (#2450)"]
paths: [src/engine/artregistry.cpp, src/space/artsubmit.cpp, src/space/machinemodels.cpp, src/space/animals.cpp, src/space/avatar.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
`art::ArtModelFor(id)` returns null when the id has no models.txt line, the file is missing, is a Git LFS pointer,
fails to load, or has not finished loading. Every caller must then draw the object's code-built model, and must not
remove that code path when a `.glb` lands (user ruling 2026-11-29, #2450: code models stay as the fallback; swaps
happen one model at a time).

Why: hosted CI and fresh clones have pointer files, loads are asynchronous, and a table typo drops entries.

If broken: the object is invisible wherever the model is absent (hosted CI, the first frames, a clone without
`git lfs pull`), or a plot part disappears because the mesh skipped its cell and nothing drew it.

Related promise: a failed **reload** keeps the model already shown, so a half-written export does not flicker back
to the code model.
