---
id: art.overview
title: Art on one page: .glb models, the models.txt table, loading, drawing, storage
kind: overview
area: art
topics: [models, glb, pipeline, lfs, threads]
sources: [src/engine/artmodel.h, src/engine/artregistry.h, src/engine/artdraw.h, src/space/artsubmit.cpp:ArtGame_Install, src/engine/scene.cpp, resources/data/models.txt, docs/art/assets.md, docs/art/style-guide.md, "docs/notes/decisions.md Art overhaul and content workflow (2026-11-29)", "#2450", "#2454"]
paths: [src/engine/artmodel.h, src/engine/artregistry.h, src/engine/artdraw.h, src/space/artsubmit.cpp, resources/data/models.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
The Art area owns the art pass (#2450) and the asset pipeline: how a game object gets a `.glb` model in place of its
C++-built ("code") model. Every model is optional: an object without one draws its code model (`art.invariant-code-fallback`).

**The chain, in order.**
1. **Sources** are Blender Python scripts on the share (`Z:\art-sources\<pack>\<name>_build.py`, helpers in
   `Z:\art-sources\lib\`: `artkit.py`, `creaturekit.py`, `tiles.py`). Not in git. `tools/art/build_model.sh` runs one;
   `tools/art/rebuild_all.sh` holds the manifest of all. See `art.recipe-add-model`.
2. **Exports** are `assets/models/<pack>/<name>.glb`, in Git LFS, textures embedded. 131 files in 11 packs at this
   commit; CI static check 12 enforces size, LFS and licence rules. See `art.asset-storage-budgets`.
3. **The table** `resources/data/models.txt` maps an object id (`part:anvil`, `creature:woolback`, `item:pickaxe`,
   `avatar:player`, `proj:arrow`, `port:belt`, `workpiece:bar`) to a file: 128 `model` lines. See `art.registry-models-txt`.
4. **The loader** (`src/engine/artmodel.cpp:LoadArtModel`, namespace `art`) parses a `.glb` into an `ArtModel` on a
   job thread, without GL. See `art.model-loader`.
5. **The registry** (`src/engine/artregistry.cpp`): `art::ArtModelFor(id)` returns the model or null; `ArtModels_Poll`
   swaps in finished loads and hot-reloads changed files every 0.5 s.
6. **The game side** (`src/space/artsubmit.cpp`): `ArtGame_Install` (called once from `src/space/main.cpp`) sets
   `Scene::onSubmitModels`. Each frame it polls the registry, then machines, animals, avatars and arrows submit
   instances. See `art.submit-paths`, `art.machine-part-art`, `art.creature-avatar-posing`.
7. **The GPU side** (`src/engine/artdraw.cpp`, owned by Lighting and Graphics): `ArtDraw_Submit` queues an instance;
   the scene draws the queue into the near shadow cascades and the lit main pass. See `art.contract-artdraw`.

**Threads.** `LoadArtModel` runs on the job system (`WorldJobs()`); everything else (`ArtModelFor`, `ArtModels_Poll`,
all submits, all GL) is main thread only. See `art.invariant-registry-main-thread`.

**Also Art's.** The pixel-tile atlas for building shapes (`resources/textures/parts_tiles.png`, bound by
`src/engine/plots.cpp:PartTiles`, sampled in `resources/parts.fs`; `art.part-tiles`); spell fx meshes in `assets/models/fx/` (`bolt_core.glb` is loaded
by raylib `LoadModel` in `src/space/projectiles.cpp:BoltCore`, not through models.txt or `LoadArtModel`, so the
loader's rules do not apply to it); held-item models (`art.held-items`); the style guide and inventory in `docs/art/`.

**Not Art's.** The editor (`editor.exe`, #2455: Tools and CI). The shaders `resources/art.vs`, `art.fs`,
`art_depth.fs` and culling (Lighting and Graphics). "Art mode" on deweyserver is a GPU switch for ComfyUI
(`tools/llm-bench/server/comfyui/art-mode.sh`), an Infrastructure matter: code_worker jobs fail while it is on.

**Traps for a spec writer.**
- A plot part's model is drawn through a mirror; an off-centre model can come out flipped (`art.gotcha-plot-mirror`).
- Material, node and clip names are an interface: the game looks them up by string (`art.invariant-names-are-interface`).
- Hosted CI and any checkout without `git lfs pull` see pointer files: models never load there (`art.gotcha-lfs-pointers`).
- No env switch exists in `src/engine/art*.cpp`; tests use `art::ArtModels_TestEntry` and `Machines_TestLook`. One
  legacy switch sits beside the pipeline: `RAYLIBGAME_AVATAR_GLTF` (`art.switch-avatar-gltf`).
- Art scenario shots are recordings, not checks (`art.gotcha-shot-tolerance`).
- Code still draws over a model, and chimney smoke does not turn with it yet (`art.gotcha-code-overlays`,
  `art.gotcha-smoke-not-turned`).
- On the Blender side: `art.gotcha-blender-script-traps`, `art.gotcha-tile-png-cache`, `art.gotcha-tiles-read-dark`.
- "Merged" in a handoff or PR body is a claim: check staging (`art.gotcha-commit-after-merge`).
