---
id: tools-and-ci.gotcha-scenarios-not-gtest-filter
title: "Scenarios are not gtest tests: gtest_filter selects none; run $GAME --scenario as the test_cmd"
kind: gotcha
area: tools-and-ci
topics: [code_worker, scenarios, test_cmd, specs]
sources: ["CMakeLists.txt", "src/space/scenario.h:SCENARIO", "src/space/scenario.cpp:Scenario_PrepareArgs", "tools/llm-bench/worker.sh", "tools/llm-bench/bin/testcmd.sh", "kb proposal #1630"]
paths: ["CMakeLists.txt", "src/space/scenario.cpp", "tools/llm-bench/worker.sh", "tools/llm-bench/bin/testcmd.sh"]
confidence: code-verified
supersedes: []
verified: 2026-12-16 e3a757f9 lw23-kb-card-1630
status: draft
---
tests/scenarios/*.cpp are not gtest tests. SCENARIO(NAME) declares a static builder function and a static ScenarioRegistrar (src/space/scenario.h:177,182-185), and CMakeLists.txt globs tests/scenarios/*.cpp into the game exe (CMakeLists.txt:242-243). The game_tests sources are the src/engine and src/space .cpp files carrying a RAYLIBGAME_UNIT_TESTS block (CMakeLists.txt:328-335,340); tests/scenarios/*.cpp is not among them, so `$GAME_TESTS --gtest_filter=area/name` matches zero tests: a run that passes that way has verified nothing. The runner is the game binary: `$GAME --scenario area/name` (Scenario_PrepareArgs parses it, scenario.cpp:496; a selection matching nothing exits 2, :527; --scenario-no-record at :504; the full flag list is in tools-and-ci.contract-scenario-harness). worker.sh labels a test_cmd mentioning TESTS unit, else one containing --scenario scenario (:191-192); testcmd.sh does the full game build, wraps the command in `timeout 600 bash -c` (:35) and takes the verdict from results.json or `scenario: ... -> PASS|FAIL` lines, FAIL exiting 1 (:41-49).
