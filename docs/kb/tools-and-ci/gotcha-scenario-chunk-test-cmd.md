---
id: tools-and-ci.gotcha-scenario-chunk-test-cmd
title: "A code_worker chunk that edits only a scenario file is not compiled by a $TESTS test_cmd"
kind: gotcha
area: tools-and-ci
topics: [code_worker, test_cmd, scenarios]
sources: ["CMakeLists.txt:SCENARIO_SOURCES", "tools/llm-bench/worker.sh:job_kind", "tools/llm-bench/bin/testcmd.sh", "kb proposal 1938"]
paths: [tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
tests/scenarios/*.cpp are compiled into the game exe only, never into game_tests. A test_cmd that only runs `$TESTS --gtest_filter=...` therefore passes on a scenario-file change that does not even compile: it is KIND unit, and with a warm build cache testcmd.sh skips the game build.

Make the game get built:

- Run the scenario (`$GAME --scenario area/name`) when it fits the 600 s test timeout: tools-and-ci.gotcha-code-worker-runs-scenarios.
- For a build-only check, give a test_cmd that mentions `$GAME` without `--scenario`, such as `$GAME --test-netproto` (no window, no world). With no TESTS in it this is KIND game, a full build. It passes on the base too, so set must_fail_on_base false and have the reviewer run the scenario.

A test_cmd with both `$TESTS` and `$GAME` also takes the full build: testcmd.sh skips it only when the command mentions neither GAME nor `--scenario`.
