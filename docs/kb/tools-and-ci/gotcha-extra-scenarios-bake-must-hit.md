---
id: tools-and-ci.gotcha-extra-scenarios-bake-must-hit
title: "extra_scenarios bypasses tag filtering but inherits RAYLIBGAME_BAKE_MUST_HIT=1"
kind: gotcha
area: tools-and-ci
topics: [runner, scenarios, dispatch, erosion-bake]
sources: [.github/workflows/selfhosted.yml, tools/ci/static_checks.sh, src/space/scenario.cpp:Finish, src/engine/world.cpp:JoinedErosionCachePath, tools/ci/gpu_lock.sh, "#1447", "#2294", "#4368", "#3893"]
paths: [.github/workflows/selfhosted.yml, tools/ci/static_checks.sh, src/space/scenario.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ec8041b1 kb-ci-gotchas-3893-n
status: draft
---
The 'Extra scenarios' step of the linux-cpu job (.github/workflows/selfhosted.yml) runs the scenario names given in the dispatch input extra_scenarios as --scenario arguments, under gpu_lock.sh exclusive with --scenario-no-record. It is gated only on the build's success and a non-empty input, with no tier gate and no tag filtering, so a scenario carrying a local-only tag (LOCAL_ONLY_TAGS in tools/ci/static_checks.sh) that tag selection would never pick does run on request. Gotcha: the step sets no RAYLIBGAME_BAKE_MUST_HIT and inherits the job's 1, so a named scenario that cold-bakes fails 'unexpected cold bake' (src/space/scenario.cpp:Finish; tools-and-ci.switch-bake-must-hit). The warm-up step seeds the shared bake cache with world/stones-per-biome; a named scenario hits it only through a matching cache key: seed plus world-gen params plus bodies (src/engine/world.cpp:JoinedErosionCachePath). A name that matches no scenario is silent: verdict lines are grepped into the step summary with || true.
