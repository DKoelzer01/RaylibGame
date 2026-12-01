#!/bin/bash
# (#2882) The art models (*.glb, Git LFS since #2453) for a runner job that runs the game. A checkout without `lfs: true`
# leaves ~130-byte pointer files, so a scenario that draws a model (visual/machine-states) waits for a model that never loads.
#
#   tools/ci/lfs_models.sh        run from the repo root, after actions/checkout
#
# Not `lfs: true` on every checkout: that downloads all ~130 models on each run, against the GitHub LFS bandwidth quota
# (user, 2026-12-01: cache them on deweyserver). The LFS object store lives in a directory on the runner that outlives the
# workspace: the jobs run in containers and only the runner's ci-persist directory (a host bind mount per runner, so the models
# download once per runner) survives a run: LFS_CACHE, default $GITHUB_WORKSPACE/../ci-persist/lfs. `lfs.storage` points
# git-lfs at it, so `git lfs pull` downloads only the objects the directory lacks (a new or changed model) and checks the rest
# out from it. Keep it to the LFS objects (the runner's disk is 87% full).
#
# Needs git-lfs on the runner. Without it the step says so and the models stay pointers (the scenarios that need one fail as
# before): installing it needs root on deweyserver, which is the user's call. Never fails the job: a missing model is a
# scenario's verdict, not the build's. GH_TOKEN (the job's GITHUB_TOKEN, contents: read) authenticates the download, since the
# checkout does not persist credentials.
set -uo pipefail
if [ -n "${LFS_CACHE:-}" ]; then cache="$LFS_CACHE"
elif [ -d "${GITHUB_WORKSPACE:-.}/../ci-persist" ]; then cache="$(cd "${GITHUB_WORKSPACE:-.}/../ci-persist" && pwd)/lfs"
else cache="$HOME/.cache/raylibgame-lfs"; echo "::notice::lfs_models: no ci-persist directory beside the workspace: the cache is $cache and may not outlive the job"; fi

if ! git lfs version > /dev/null 2>&1; then
    echo "::warning::lfs_models: git-lfs is not installed on this runner: assets/models/**/*.glb stay LFS pointers (#2882)"
    exit 0
fi
pointers=$(git ls-files -- 'assets/*.glb' | while read -r f; do head -c 40 "$f" 2> /dev/null | grep -q '^version https://git-lfs' && echo "$f"; done | wc -l)
if [ "$pointers" -eq 0 ]; then echo "lfs_models: no pointer files, nothing to fetch"; exit 0; fi

mkdir -p "$cache"
git config --local lfs.storage "$cache"
auth=()
[ -n "${GH_TOKEN:-}" ] && auth=(-c "http.https://github.com/.extraheader=AUTHORIZATION: basic $(printf 'x-access-token:%s' "$GH_TOKEN" | base64 -w0)")
before=$(find "$cache/objects" -type f 2> /dev/null | wc -l)
if git "${auth[@]}" lfs pull; then
    after=$(find "$cache/objects" -type f 2> /dev/null | wc -l)
    left=$(git ls-files -- 'assets/*.glb' | while read -r f; do head -c 40 "$f" 2> /dev/null | grep -q '^version https://git-lfs' && echo "$f"; done | wc -l)
    echo "lfs_models: $pointers pointer files, $((after - before)) objects downloaded ($before were cached), $left still pointers (cache $cache)"
else
    echo "::warning::lfs_models: git lfs pull failed: the models stay pointers (#2882)"
fi
exit 0
