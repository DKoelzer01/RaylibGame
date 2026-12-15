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
The "local" tag has one reader at check time: static check 5 in tools/ci/static_checks.sh counts it among LOCAL_ONLY_TAGS (perf, visual, fx, light, local), which satisfies the one-list-or-local-only rule and marks intent. At run time the scenario matcher (Matching in src/space/scenario.cpp) selects by scenario name, `tag:` selectors, `all`, the skip list (RAYLIBGAME_SCENARIO_SKIP_FILE, set to tools/ci/nightly_scenarios.txt only when the planned tier is not full) and the picture and GPU filters; tags reach it only through `tag:` selectors. A scenario runs on the runner only when one of its tags appears in the workflow's four `--scenario tag:` lists, and "local" is in none of them: tests/scenarios/llm_api_fake.cpp (tags llm, local) stays off the runner because "llm" is in no list. Keeping a scenario local means keeping every one of its tags out of the lists; adding an area tag to a list silently pulls local-tagged siblings onto the runner.
