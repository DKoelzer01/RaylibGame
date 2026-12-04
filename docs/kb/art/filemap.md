---
id: art.filemap
title: Which files hold the art pipeline
kind: filemap
area: art
topics: [files, models, tools, docs]
sources: [src/engine/artmodel.h, src/engine/artregistry.h, src/engine/artdraw.h, src/space/artsubmit.cpp, tools/art/build_model.sh, tools/art/rebuild_all.sh, tools/ci/asset_budgets.sh, tools/ci/lfs_models.sh, docs/art/assets.md]
paths: [src/engine/artmodel.h, src/engine/artregistry.h, src/engine/artdraw.h, src/space/artsubmit.cpp, tools/art/rebuild_all.sh, tools/ci/asset_budgets.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
**Engine (`src/engine/`)**
- `artmodel.h/.cpp`: `art::ArtModel`, `LoadArtModel`, pose maths; unit tests `ArtModel.*` at the end of the .cpp.
- `artregistry.h/.cpp`: models.txt parser, `ArtModelFor`, `ArtModels_Poll`, hot reload; tests `ArtRegistry.*`.
- `artdraw.h/.cpp`: GPU side (Lighting and Graphics): `ArtDraw_Submit`, `ArtTint`; tests `ArtTint.*`.
- `plots.h/.cpp`: `gPartArtModel`, `gPartArtModelOf`, `Plot::remeshAll`, `PartTiles` (the shape tile atlas).
- `scene.h/.cpp`: `Scene::onSubmitModels` and the three `ArtDraw_*` calls in the frame.

**Game (`src/space/`)**
- `artsubmit.h/.cpp`: `ArtGame_Install`, the per-frame submit order, the part caches.
- `machinemodels.h/.cpp`: plot parts (ids, placement, adapters, workpieces, ports, machine looks) and the code models.
- `animals.cpp`: `Animals_SubmitArt`, `SpeciesArt`. `avatar.cpp`: `Avatar_SubmitArt`.
- `viewmodel.cpp`: first-person held items (`ArtDraw_DrawNow`). `projectiles.cpp`: `proj:arrow`, the fx bolt core
  (`BoltCore`, raylib `LoadModel`).
- `rotationmodels.cpp`, `multiblockmodels.cpp`: code-drawn turning parts and lamps over the models.

**Data and assets**
- `resources/data/models.txt`: the table. `resources/art.vs`, `art.fs`, `art_depth.fs`: shaders.
- `resources/textures/parts_tiles.png` and `resources/parts.fs`: pixel tiles on building shapes.
- `assets/models/<pack>/*.glb` + `LICENSE.txt`: packs `creatures`, `fx`, `machines`, `meteorites`, `ports`,
  `rocketry`, `ruins`, `stations`, `test`, `tools`, `workpieces` (131 files; `fx` holds `bolt_core.glb` and `burst_shell.glb`). `assets/models/default/` and `assets/textures/`
  are legacy plain-git files.
- `.gitattributes`: `*.glb` in LFS.

**Tools and CI**
- `tools/art/build_model.sh`, `tools/art/rebuild_all.sh` (the manifest of every model's script).
- `tools/ci/asset_budgets.sh` + `asset_budgets.txt` (static check 12, called from `tools/ci/static_checks.sh`),
  `tools/ci/test_asset_budgets.sh`, `tools/ci/lfs_models.sh` (runner LFS cache).

**Docs:** `docs/art/assets.md` (storage, export), `style-guide.md`, `inventory.md` + `inventory.tsv`.

**Tests:** `tests/scenarios/visual_art_*.cpp` (37 scenarios), `visual_machine_states.cpp`.

**Outside git (the share):** `Z:\art-sources\<pack>\*_build.py`, `Z:\art-sources\lib\{artkit,creaturekit,tiles}.py`,
`Z:\art-sources\tiles\` (tile PNGs). Shot baselines: `Z:\claude-media\raylib-baselines\<scenario>\`.
