---
id: art.contract-ci-lfs
title: Art models and CI: who fetches LFS bytes, and what each side must tolerate
kind: contract
area: art
areas: [art, tools-and-ci]
topics: [lfs, ci, runner, quota]
sources: [tools/ci/lfs_models.sh, .github/workflows/selfhosted.yml, tools/ci/asset_budgets.sh, tools/ci/static_checks.sh, src/engine/artregistry.cpp, docs/art/assets.md, "#2453", "#2882"]
paths: [tools/ci/lfs_models.sh, .github/workflows/selfhosted.yml, tools/ci/asset_budgets.sh, docs/art/assets.md]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
**Why a contract:** GitHub LFS bandwidth is metered (docs/art/assets.md: 10 GiB a month on the free plan, an
unchecked figure), and every full download of the models counts.

**Tools and CI promises.**
- Hosted CI never downloads LFS: no workflow sets `lfs: true`. Builds, `game_tests` and static checks see pointer
  files. Static check 12 reads git objects only.
- The deweyserver runner: two jobs in `.github/workflows/selfhosted.yml` run `bash tools/ci/lfs_models.sh` right
  after checkout (step "Art models from the runner's LFS cache (#2882)"). It points `lfs.storage` at a cache that
  outlives the workspace (`LFS_CACHE`, default `../ci-persist/lfs` beside the workspace, else `$HOME/.cache/raylibgame-lfs` with a notice), so `git lfs pull` downloads only new or changed
  objects. It exits 0 always: without git-lfs or on a failed pull it warns and the models stay pointers.

**Art promises.**
- Nothing in the build, the unit tests or a headless scenario needs a loaded `.glb`: a pointer is a normal state
  (`art.invariant-code-fallback`); `ArtRegistry.ShippedModelsLoad` accepts pointers.
- Every `.glb` is a pointer in git, within budget, in a licensed pack (`art.asset-storage-budgets`).
- Models stay small (the 256 KB budget), so the cache stays small: the script's header notes the runner's disk is
  87% full.

**Stale text:** docs/art/assets.md says the runner pull is "Not wired yet" and that the repo is public so no
credentials are needed. On staging it is wired, and the script passes `GH_TOKEN` because the checkout does not
persist credentials.

**Unknown here:** whether every runner container has git-lfs (the script only warns). Evidence that it works:
`visual/machine-states` has passed on the runner since 2026-12-01 (scenario_history).
