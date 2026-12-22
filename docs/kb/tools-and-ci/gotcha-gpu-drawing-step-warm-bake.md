---
id: tools-and-ci.gotcha-gpu-drawing-step-warm-bake
title: "The linux-gpu drawing step borrows a sibling slot's erosion bake and waits for a quiet box, and runs no warm-up bake of its own"
kind: gotcha
area: tools-and-ci
topics: [ci, runner, scenarios, gpu, erosion-cache]
sources: [.github/workflows/selfhosted.yml, tools/ci/warm_bake_cache.sh, tools/ci/selfhosted_env.sh, tools/ci/nightly_scenarios.txt, "#3519", "#3893"]
paths: [.github/workflows/selfhosted.yml, tools/ci/warm_bake_cache.sh, tools/ci/selfhosted_env.sh]
confidence: code-verified
supersedes: [tools-and-ci.gotcha-gpu-drawing-step-no-load-wait]
verified: 2026-12-22 1c36ae1f kb-tools-batch3
status: draft
---
The drawing step runs all selected drawing scenarios in one game process, behind `wait_load.sh` and a shared GPU lock.
Instead of a warm-up it runs `tools/ci/warm_bake_cache.sh`, which copies the newest `slot*/run/saves/bench.sav.erosion`
under `ci-persist` into its own run folder when that is newer than its own copy (files written in the last 120 s are
skipped). The step sets `RAYLIBGAME_BAKE_MUST_HIT` to 0, so a stale or missing cache shows only as a slow cold bake.

A job holds one `ci-persist/slotN` for its whole life and the slot's `run/` folder stays for the next job
(`tools/ci/selfhosted_env.sh`): the script reads sibling slots and writes only into its own run folder.

On a never-idle timeout here, check the machine load and the bake lines in the log before blaming the scenario. The
drawing scenarios quarantined for this step are in `tools/ci/nightly_scenarios.txt` (#3519).
