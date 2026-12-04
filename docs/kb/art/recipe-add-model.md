---
id: art.recipe-add-model
title: How to add or change a model, from Blender script to a checked scenario shot
kind: recipe
area: art
topics: [blender, export, models-txt, scenario, capture]
sources: [tools/art/build_model.sh, tools/art/rebuild_all.sh, docs/art/assets.md, docs/art/style-guide.md, resources/data/models.txt, tests/scenarios/visual_art_anvil.cpp, src/space/scenario.cpp:CompareShot, "docs/notes/incidents.md 2026-11-29, 2026-11-30", "C:/Users/dewey/RaylibGame-art/build/session-handoff.md"]
paths: [tools/art/build_model.sh, tools/art/rebuild_all.sh, resources/data/models.txt, docs/art/assets.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
1. **Issue first**, then check `resources/data/models.txt`: does the object already have a line? Find the code model
   and what stays code-drawn over it (`art.gotcha-code-overlays`).
2. **Script.** Copy the nearest `Z:\art-sources\<pack>\*_build.py` (machines: `steam_build.py` or `early_build.py`;
   quadrupeds: `quadruped_build.py`; held tools: `handtools_build.py`). Follow `docs/art/style-guide.md`: metres,
   +Y up, +Z the front, origin where the code model's is, 64 px tiles, tintable materials white and named for their
   role. Several models share one script through an env var (`MODEL=`, `PART=`, `ITEM=`, `SPECIES=`...).
3. **Build:** `[MODEL=x] tools/art/build_model.sh Z:/art-sources/<pack>/<script>.py [preview dir]`. It waits out
   another session's quiet window (`tools/slot.sh wait-quiet`), runs headless Blender 5.3 at low priority with a
   900 s timeout, and prints the triangle count and the log path. `BLENDER=` overrides the exe path. Give the preview
   dir as an absolute path. Look at the previews.
4. **Manifest:** add the script (with its env assignment, or `-`) to the list in `tools/art/rebuild_all.sh`, or a
   later tile change will not re-export the model.
5. **Pack:** a new `assets/models/<pack>/` needs `LICENSE.txt`. Confirm the file is an LFS pointer in git
   (`git lfs ls-files`), under 256 KB.
6. **Table:** one `model <kind>:<name> <pack>/<file>.glb` line in models.txt, placed anywhere (appending at the end
   avoids conflicts between open PRs). The running game picks it up within about half a second.
7. **Scenario:** extend or add `tests/scenarios/visual_art_<x>.cpp` on the pattern of `visual_art_anvil.cpp`: tags
   `{"visual", "art"}`, `s.needsRender = true`, wait until `art::ArtModelFor(id)` is non-null, check a draw counter,
   take a `c.shot(name, 100.0)` (a recording: it cannot fail, `art.gotcha-shot-tolerance`). Re-run `cmake build/check` for a new .cpp. Run it on this PC in the machine slot;
   `RAYLIBGAME_BASELINE_UPDATE=1` rewrites the shot baselines (`art.switch-baseline-update`).
8. **Look at the shot yourself** (`art.gotcha-lastcount`), from the sun side; copy evidence to `Z:\claude-media\`.
9. Before pushing: `git diff --stat origin/staging...HEAD` must list only your art files (incident 2026-11-30: a WIP
   commit on a stale tree reverted unrelated staging files, PR #2645).

Notes: the same script gives the same bytes, so an unchanged rebuild shows no git diff (docs/art/assets.md).
glTF-Validator and gltfpack are not installed (`art.state`); `cgltf_validate` in the loader is the only validation.
Script traps: `art.gotcha-blender-script-traps`, `art.gotcha-tile-png-cache`, `art.gotcha-plot-mirror`. Code that adds
`renderOrigin` uses to a file (machinemodels.cpp has 14) trips static check 4's warning: refresh
`tools/ci/render_origin_baseline.txt` in the same PR.
