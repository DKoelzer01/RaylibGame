---
id: art.submit-paths
title: Who submits art models each frame, and how a model swap reaches the plot mesh
kind: subsystem
area: art
topics: [submit, plots, remesh, creatures, avatar, viewmodel, projectiles]
sources: [src/space/artsubmit.cpp:ArtGame_Install, src/space/artsubmit.cpp:Submit, src/engine/plots.h:gPartArtModel, src/engine/plots.h:gPartArtModelOf, src/engine/plots.cpp, src/space/machinemodels.cpp:Machines_SubmitArt, src/space/animals.cpp:Animals_SubmitArt, src/space/avatar.cpp:Avatar_SubmitArt, src/space/projectiles.cpp, src/space/viewmodel.cpp, "#2452", "#2465"]
paths: [src/space/artsubmit.cpp, src/engine/plots.h, src/engine/plots.cpp, src/space/machinemodels.cpp, src/space/animals.cpp, src/space/avatar.cpp, src/space/projectiles.cpp, src/space/viewmodel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
`ArtGame_Install(world, &players)` (`src/space/artsubmit.cpp`, called once from `src/space/main.cpp`) wires three things:
`Scene::onSubmitModels`, and the two plot hooks `gPartArtModel(PartType)` and `gPartArtModelOf(const Part&)`
(declared in `src/engine/plots.h`; engine code, so the game installs them as function pointers).

**Each frame, `Submit` runs in this order:**
1. `art::ArtModels_Poll(GetTime())`. If it swapped any model in: both per-part caches are cleared,
   `Machines_ArtChanged()` rebuilds the machine spot lists, and **every plot on every body** gets `remeshAll()`.
2. `Machines_SubmitArt(world)`: plot parts (`art.machine-part-art`).
3. `Animals_SubmitArt(world)`: creatures, and humanoid creatures through the avatar path.
4. `Avatar_SubmitArt(world, players)`: the other players (`art.creature-avatar-posing`).
5. `Projectiles_SubmitArt(world)`: arrows in flight by `proj:arrow`.

**The plot mesh hook.** When a plot section is meshed (plots.cpp), a part for which
`gPartArtModelOf(part)` (or, if that hook is null, `gPartArtModel(part.type)`) is true is **left out of the static
mesh**: its `.glb` draws it instead. The answers are cached per part type and per (type, material) in artsubmit.cpp,
because the mesher asks once per cell; that is why a swap must clear the caches and remesh.

**Outside the queue.** The first-person viewmodel (`src/space/viewmodel.cpp`) draws held items (`item:<id>`) with
`ArtDraw_DrawNow`, after the main pass. Spell bolts load `assets/models/fx/bolt_core.glb` by path with raylib
`LoadModel` (`src/space/projectiles.cpp:BoltCore`; a sphere when the file is missing), not through models.txt or
`LoadArtModel`. See `art.held-items`.

**Why it matters for a spec.**
- A new kind of object drawn by a model needs: an id scheme, a `*_SubmitArt` function called from `Submit`, and code
  that skips the code model when `ArtModelFor` returns a model. The fallback must stay (`art.invariant-code-fallback`).
- A plot part with a models.txt line but no submit path would vanish: the mesh skips it and nothing draws it. Parts
  are covered because `SpotsOf` gives any part with a model an art-only spot; check that for a new part class.
- A hot reload of any model remeshes all plots: fine while editing art, not something to trigger every frame.
