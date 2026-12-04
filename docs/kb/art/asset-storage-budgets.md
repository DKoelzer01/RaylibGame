---
id: art.asset-storage-budgets
title: Where art files live and what static check 12 refuses
kind: subsystem
area: art
topics: [lfs, budgets, licence, ci, storage]
sources: [tools/ci/asset_budgets.sh, tools/ci/asset_budgets.txt, tools/ci/static_checks.sh, tools/ci/test_asset_budgets.sh, .gitattributes, docs/art/assets.md, src/engine/artmodel.h:kMaxImageSize, "#2453", "decisions.md 2026-11-29 Art overhaul"]
paths: [tools/ci/asset_budgets.sh, tools/ci/asset_budgets.txt, .gitattributes, docs/art/assets.md]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
**Layout.** `assets/models/<pack>/<name>.glb` is the export the game loads, in Git LFS (`.gitattributes`: `*.glb`
only). Textures are embedded in the `.glb`. Each pack folder holding a `.glb` needs a `LICENSE.txt`. Blender sources
and build scripts stay on the share (`Z:\art-sources\<pack>\`), never in the repo (user ruling 2026-11-29: a `.blend`
in LFS costs quota on every save).

**Static check 12** (`tools/ci/asset_budgets.sh [BASE]`, run by `tools/ci/static_checks.sh`). It reads git objects
only (`git ls-tree`, `git cat-file`): no checkout and no LFS download. Errors:
- a file with a budgeted extension committed as a raw binary instead of an LFS pointer (git-lfs was not installed);
- the size recorded in the pointer over the budget in `tools/ci/asset_budgets.txt`: `glb 262144` (256 KB, GUESS);
- any `.blend` (or `.blend1`...) anywhere in the repo;
- an `assets/models/<pack>/` with a `.glb` and no `LICENSE.txt`.
It prints one summary line: models in LFS, their bytes, `assets/` total, and the change against BASE.

**Checked elsewhere:** a texture over 512 x 512 px is refused at load (`art::kMaxImageSize`), so the model falls
back to code; `ArtRegistry.ShippedModelsLoad` fails on it where the real files are present.

**LICENSE.txt content:** one line `in-house: ...` for art made for this game (the existing packs name the build
script), or for third-party art the source URL, the licence and the author, one line per model.

**Changing a budget:** edit `tools/ci/asset_budgets.txt` (and `kMaxImageSize` plus `docs/art/assets.md` for the
texture size). The numbers are GUESSes the user has not confirmed (`art.switch-budget-guesses`).

**Tests of the check:** `bash tools/ci/test_asset_budgets.sh` builds throwaway repos with hand-written pointers.
No workflow or script on staging calls it (seen: no reference outside the file itself), so run it by hand after
changing the check.

Do not: commit a `.glb` on a machine without `git lfs install` (the bytes stay in history for ever; fix with
`git rm --cached` and add again, as the error says); add a new LFS extension without a budget line.
