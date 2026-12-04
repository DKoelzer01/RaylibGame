---
id: tools-and-ci.gotcha-shallow-fetch-in-shared-repo
title: A --depth fetch in a CI script made the shared PC repository shallow
kind: gotcha
area: tools-and-ci
topics: [git, worktrees, ci-scripts]
sources: [docs/notes/incidents.md, tools/ci/reservation_clash.sh, tools/ci/known_list.sh, tools/ci/gpu_changes.sh, tools/ci/ci_plan.sh, "#2009"]
paths: [tools/ci/reservation_clash.sh, tools/ci/known_list.sh, tools/ci/gpu_changes.sh, tools/ci/ci_plan.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
**Symptom (2026-11-27):** in every worktree on the PC, merging `origin/staging` failed with "unrelated histories".

**Cause:** `tools/ci/reservation_clash.sh` (#2009), written for hosted CI's shallow checkout, fetched the base
branches with `--depth=1`. Run locally, that cut the history of the one `.git` all worktrees share.

**Fix:** `git fetch --unshallow origin` repaired it. `reservation_clash.sh`, `known_list.sh` and `gpu_changes.sh` now
use `--depth` only when `git rev-parse --is-shallow-repository` prints `true`.

**Still open:** `tools/ci/ci_plan.sh` fetches its bases with `--depth=300` and no such test (affected tier). Do not
run it, `--dry` included, in a PC checkout until it has the guard (read from the code, not tried; no issue found).

**Rule for any script under `tools/` that fetches:** test is-shallow first. A script written for CI will be run on
the PC sooner or later (prereview runs the static checks locally).
