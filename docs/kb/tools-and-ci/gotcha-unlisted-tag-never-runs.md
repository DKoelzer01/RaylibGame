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
verified: 2026-12-15 4bb154e6 kb-ci-gotchas-3893-m
status: draft
---
The self-hosted runner picks scenarios by tag from fixed lists in .github/workflows/selfhosted.yml: the linux-cpu Headless scenarios parts 1 and 2, pose-twins, worldgen - the four `--scenario tag:` lines static check 5 (tools/ci/static_checks.sh) reads. The selection parser (Matching in src/space/scenario.cpp) matches only `tag:` entries against scenario tags, so a tag in no list is invisible to CI: a rocket scenario overriding its tags to { "space" } never runs. Check 5 fails a scenario in no list, but it sees only the first scenario of each file (tools-and-ci.invariant-scenario-one-runner-step) and exempts local-only tags (perf, visual, fx, light, local): a scenario with only one passes check 5 in no list. Rocket scenarios keep the tags their Common() helper sets in tests/scenarios/rocket_frames.cpp ({ "frames", "local" }). Before adding or overriding a tag, check the workflow's lists; a new tag must join one list, in the same PR.
