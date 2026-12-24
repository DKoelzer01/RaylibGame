---
id: art.invariant-registry-main-thread
title: The art registry is main-thread only; a ModelEntry pointer dies at the next poll
kind: invariant
area: art
topics: [threads, registry, lifetime]
sources: [src/engine/plots.cpp:Plot::rebuildDirty, src/engine/artregistry.h, src/engine/artregistry.cpp:ArtModels_Poll, src/engine/artregistry.cpp:LoadTable, src/engine/artregistry.cpp:StartLoad, src/space/artsubmit.cpp]
paths: [src/engine/artregistry.cpp, src/engine/artregistry.h, src/space/artsubmit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
`art::ArtModelFor`, `art::ArtAttachRules`, `art::ArtModels_Poll` and every `ArtDraw_*` call run on the main thread
(the registry's maps have no lock). Only `LoadArtModel` runs on a job thread; its result appears at the next poll.

The `const ModelEntry*` from `ArtModelFor(id, &entry)` and the vector from `ArtAttachRules()` are valid only until
the next `ArtModels_Poll` or `ArtModels_TestEntry`: a table reload (`LoadTable`) replaces the slots. Keep the
`shared_ptr<const ArtModel>` to hold a model longer; re-ask for the entry each frame; key cached clip, joint or
material indices on `ArtModel::generation`.

If broken: a worker calling `ArtModelFor` races the registry (a rare crash or wrong model); a cached entry pointer
dangles once models.txt is edited while the game runs.

The plot hooks `gPartArtModel`/`gPartArtModelOf` call `ArtModelFor` on a cache miss, so they rely on plot meshing
being main-thread: today `PlotSet::meshDirty` / `Plot::rebuildDirty` -> `buildSection` makes GL calls (inferred). Never move it to a worker.
