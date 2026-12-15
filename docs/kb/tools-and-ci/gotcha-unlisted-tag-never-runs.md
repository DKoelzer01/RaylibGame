---
id: tools-and-ci.gotcha-unlisted-tag-never-runs
title: "A scenario tagged with a tag the runner does not list never runs in CI"
kind: gotcha
area: tools-and-ci
topics: [scenarios, tags, runner, ci]
sources: [.github/workflows/selfhosted.yml, tests/scenarios/rocket_frames.cpp, src/space/scenario.cpp, "#3893"]
paths: [.github/workflows/selfhosted.yml, tests/scenarios/rocket_frames.cpp, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 66fbebe6 kb-card-corrections-3893-ab
status: draft
---
The self-hosted runner selects scenarios by tag from fixed lists in .github/workflows/selfhosted.yml (the four `--scenario tag:` lines static check 5 in tools/ci/static_checks.sh reads). The selection parser (Matching in src/space/scenario.cpp) matches only `tag:` entries, so a tag in no list is invisible to CI. Check 5 sees only the first scenario of each file (tools-and-ci.invariant-scenario-one-runner-step), and its local-only exemption is any-tag: one tag matching LOCAL_ONLY_TAGS (perf, visual, fx, light, local) exempts the whole scenario from the unlisted-tag error, even when its other tags are in no list. So perf/preload-cap4 (perf, terrain; terrain is unlisted) passes check 5, yet no runner tier selects it: nogl_scenarios.sh and ci_plan.sh leave local-only scenarios out of the runner set, and only an extra_scenarios dispatch runs one by name. Before adding or overriding a tag, check the workflow's lists; a new tag joins one list in the same PR.
