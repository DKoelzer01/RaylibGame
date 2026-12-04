---
id: art.gotcha-lfs-pointers
title: Without the LFS bytes a model never loads: scenarios that wait for one time out
kind: gotcha
area: art
topics: [lfs, ci, runner, scenarios, tags]
sources: [src/engine/artmodel.cpp:IsLfsPointer, src/engine/artmodel.cpp:LoadArtModel, tools/ci/lfs_models.sh, .github/workflows/selfhosted.yml, tests/scenarios/visual_art_ranged.cpp, "#2663", "#2882"]
paths: [tools/ci/lfs_models.sh, .github/workflows/selfhosted.yml, src/engine/artmodel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a scenario step waiting for a model passes its deadline on CI or the runner, yet passes on this PC. Seen
twice: `visual/art-ranged` 0/2 on the runner (#2663), `visual/machine-states` 0/2 (#2882).

Cause: a checkout without `git lfs pull` holds ~130-byte pointer files. `LoadArtModel` refuses a pointer, and
`ArtModelFor` stays null for ever. In #2663 the tag `combat` had put a render-only art scenario into the runner's
headless batch.

On staging: hosted CI never fetches LFS (bandwidth quota). The runner's jobs run `tools/ci/lfs_models.sh` after
checkout (`art.contract-ci-lfs`); `visual/machine-states` has passed there since (scenario_history, 2026-12-04).

What to do: tag art scenarios `{"visual", "art"}` only, unless meant for a runner batch; never make a unit test or
headless scenario need a loaded `.glb`. Locally, after a clone or a new worktree: `git lfs pull`.
