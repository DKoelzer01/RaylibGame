---
id: tools-and-ci.invariant-local-tag-no-runtime-effect
title: "The local tag has no run-time effect; local-only status is emergent"
kind: invariant
area: tools-and-ci
topics: [scenarios, tags, static-checks, runner]
sources: [src/space/scenario.cpp, tools/ci/static_checks.sh, .github/workflows/selfhosted.yml, tests/scenarios/llm_api_fake.cpp, "#3893"]
paths: [src/space/scenario.cpp, tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 33c78f3e kb-ci-gotchas-1518
status: draft
---
Static check 5 in tools/ci/static_checks.sh lists "local" among LOCAL_ONLY_TAGS (perf, visual, fx, light, local), so a scenario carrying it passes the one-list-or-local-only rule. The scenario matcher (Matching in src/space/scenario.cpp) selects by scenario name, `all`, the skip list (RAYLIBGAME_SCENARIO_SKIP_FILE, set to tools/ci/nightly_scenarios.txt only when the planned tier is not full) and the picture and GPU filters; it compares tags only for a `tag:` selector. On the runner, a scenario is selected by name or by a `tag:` list, so tests/scenarios/llm_api_fake.cpp (tags llm, local) runs on the PC only: none of its tags appears in the workflow's lists. Keeping a scenario local means keeping every one of its tags out of the lists; adding an area tag to a list pulls every scenario carrying that tag onto the runner, local-tagged ones included.
