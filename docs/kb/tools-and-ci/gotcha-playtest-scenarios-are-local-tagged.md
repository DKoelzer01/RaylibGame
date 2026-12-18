---
id: tools-and-ci.gotcha-playtest-scenarios-are-local-tagged
title: "Every playtest scenario is tagged local, so CI runners never execute the AI-playtester suite"
kind: gotcha
area: tools-and-ci
topics: [scenarios, tags, playtest, ci]
sources: [tests/scenarios/playtest_stall_detect.cpp, tools/ci/static_checks.sh, tools/ci/scenario_owners.txt, tools/ci/nogl_scenarios.sh, CMakeLists.txt, "#3893"]
paths: [tests/scenarios/playtest_stall_detect.cpp, tools/ci/static_checks.sh, tools/ci/scenario_owners.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 e82a5398 kb-ci-cards-3893-aj
status: draft
---
Every tests/scenarios/playtest_*.cpp file sets s.tags = { "playtest", "local" }, and "local" is one of the local-only tags in tools/ci/static_checks.sh (LOCAL_ONLY_TAGS), so no tag-selection CI tier ever runs the AI-playtester suite: the self-hosted runner's tag lists and tools/ci/nogl_scenarios.sh both leave local-tagged scenarios out. Acceptance of a playtest issue therefore cannot be closed by a CI run: verify it with a PC or headless run, or a code_worker test_cmd ($GAME --seed N --scenario playtest/name). The way to run one named playtest scenario on the self-hosted runner is a workflow dispatch: the extra_scenarios input runs named scenarios regardless of tags (tools-and-ci.gotcha-extra-scenarios-bake-must-hit, including its inherited bake gate). The owner line is ^playtest/ in tools/ci/scenario_owners.txt. A new playtest file is auto-globbed by the root CMakeLists.txt and must keep both tags to stay off the tag-selection runners.
