# Art assets: storage, budgets and export (#2453)

How model files get into the game repo. The model pipeline that loads them is #2454; the art pass is tracked in #2450.
Budgets are GUESSes until the style test (#2452) shows what a finished model weighs.

## Folder layout

```
assets/models/<pack>/<name>.glb     the export the game loads (Git LFS)
assets/models/<pack>/LICENSE.txt    who made the pack and under what terms (required, check 12)
Z:\art-sources\<pack>\<name>.blend  the Blender source, on the deweyserver share (not in the repo)
```

- `<pack>` groups models made together (`machines`, `creatures`, `ship`, ...); `<name>` is the object id the data
  file maps to the model (#2454), lower case with underscores: `furnace.glb`, `water_wheel.glb`.
- Textures are embedded in the `.glb` (glTF binary), not separate files.
- `LICENSE.txt`: one line `in-house` for art made for this game (by a person or the local art model, #2456), or for
  third-party art the source URL, the licence (CC0 / CC-BY 4.0 / ...) and the author, one line per model.
- The legacy files already in `assets/` (`textures/ground_0010_*`, `models/default/`) are plain git files and stay so.

## Hooking a model up (`resources/data/models.txt`)

One line per model maps a game object to its file; an object with no line keeps its code-built model:

```
model creature:woolback creatures/woolback.glb scale 1 yaw 0 offset 0 0 0
clip walk trot        # the game's "walk" plays the clip named "trot"; a state with no line plays its own name
```

The running game reloads `models.txt` and every re-exported `.glb` within about half a second. A file that fails to
load (half-written, over budget) logs why and keeps the model already shown.

## Budgets (static check 12, `tools/ci/asset_budgets.sh`)

| What | Budget | Checked |
|---|---|---|
| one model `.glb`, textures included | 256 KB (GUESS) | CI, from the LFS pointer's size |
| a texture inside a model | 512 x 512 (GUESS) | at export (#2454 export step) |
| `.blend` in the repo | none | CI |
| `assets/` total and its change | reported per PR | CI job summary |

Change a budget in `tools/ci/asset_budgets.txt`. The check reads git objects only (an LFS pointer records the file's
size), so it downloads nothing.

## Git LFS

- Install once per machine: `git lfs install` (git-lfs 3.8.1 is on this PC). Without it a `.glb` is committed as a raw
  binary; check 12 refuses that, because the bytes would stay in git history for ever.
- `.gitattributes` tracks `*.glb`. Nothing else goes to LFS for now.
- **Quota** (GitHub Free, current docs): 10 GiB storage and 10 GiB download bandwidth a month for the repo owner;
  uploads cost storage, not bandwidth. 200 models at the 256 KB budget are about 50 MB of storage, well inside it.
  Bandwidth is the limit: every clone or CI job that downloads all models costs their full size, so a job that pulled
  50 MB 30 times a day would use 45 GiB a month.
- **So CI never downloads LFS files.** GitHub-hosted CI checks out with `lfs: false` (the `actions/checkout`
  default): it sees pointer files. The model loader (#2454) treats a pointer file like a missing file and draws the
  code model, so builds, unit tests and null-GL scenarios behave as before.
- **The deweyserver runner** is self-hosted, so its workspace `.git` (with `.git/lfs`) survives between runs
  (`actions/checkout` cleans the work tree, not `.git`). When a runner test needs the real models it runs
  `git lfs pull` there, which downloads only objects not already cached (each model once per change; the repo is
  public, so no credentials are needed).
  Not wired yet: nothing needs real models until #2454 lands.
- **Why Blender sources stay out:** a `.blend` is several times the size of its export and changes on every save; in
  LFS every saved version costs storage for ever and every clone costs bandwidth. On the share they cost nothing
  against the quota. (User ruling, 2026-11-29, #2453.)

## Blender export (glTF 2.0)

File > Export > glTF 2.0, with:

- Format **glTF Binary (.glb)**.
- Include: **Selected Objects** (the model and its armature only); no cameras or lights.
- Transform: **+Y Up** on. The game is Y-up, 1 unit = 1 metre: model at real size in metres.
- Before exporting: apply all transforms (Ctrl+A > All Transforms) so the object sits at scale 1, rotation 0; put the
  origin where the game places the model (the base centre for things that stand on the ground).
- Geometry: **Apply Modifiers** on, UVs on, normals on, tangents off (the game computes them), vertex colours only if
  the model uses them.
- Materials: export; images **PNG** (the loader refuses JPEG: not every raylib build decodes it). Keep textures at
  512 x 512 or less. One UV map (TEXCOORD_0); no KHR_texture_transform, morph targets or more than 4 bone
  influences: the loader ignores them and lists them in `ArtModel::warnings`.
- Animation (rigged models): **Animation** on, **Group by NLA Track**, one action per clip named after the game's clip
  (`idle`, `walk`, `run`, `attack`...); **Always Sample Animations** on; skinning on, at most 4 bone influences.
- Compression: off for now (Draco needs a decoder in the game; gltfpack may be used later in the export step, #2454).

Check the file before committing: `gltf_validator <file>.glb` reports no errors, and the size is within budget.

## Scripted models

The style-test models (#2452) are built by Blender Python scripts beside their sources
(`Z:\art-sources\<pack>\<name>_build.py`): each makes the mesh, bakes its procedural materials into one PNG, exports
the `.glb` with the settings above and renders previews. Run one with `tools/art/build_model.sh <script.py>`: it waits
out another session's quiet window (a Blender run is minutes of CPU), runs at low priority, and prints the triangle
count and file size. The same script gives the same bytes, so a rebuild that changes nothing shows no git diff.
