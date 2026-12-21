---
id: tools-and-ci.gotcha-gpu-drawing-step-no-load-wait
title: "The linux-gpu drawing step has no load gate: one game process runs every selected drawing scenario on a shared, possibly loaded GPU"
kind: gotcha
area: tools-and-ci
topics: [ci, runner, scenarios, gpu, timeouts]
sources: [.github/workflows/selfhosted.yml, tools/ci/nightly_scenarios.txt, tools/ci/selfhosted_env.sh, tools/ci/gpu_lock.sh, "#1430", "#3893"]
paths: [.github/workflows/selfhosted.yml, tools/ci/nightly_scenarios.txt, tools/ci/selfhosted_env.sh, tools/ci/gpu_lock.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ceaec799 kb-ci-gotchas-3893-s
status: draft
---

Symptom: four drawing scenarios sit quarantined in tools/ci/nightly_scenarios.txt (render/picture-sanity, render/picture-sanity-night, light/flare-cave, render/taa-resolve) after timing out on the server GPU runner. Cause: in .github/workflows/selfhosted.yml the linux-gpu drawing step runs all selected drawing scenarios in one game process under a shared GPU lock, with no wait_load gate - both wait_load calls in the workflow are in the linux-cpu headless-scenarios job - and the step sets RAYLIBGAME_BAKE_MUST_HIT to 0 with no bake warm-up, while the per-slot run folder keeps saves between runs, so the erosion cache can be cold or stale. Both jobs can run on the same machine at once. What to do: before blaming scenario code for a never-idle timeout on this step, check machine load and cache state; the fix lane is a load gate, warm-up or exclusivity for the drawing step, not raised deadlines (see tools-and-ci.runner-slots-and-locks).
