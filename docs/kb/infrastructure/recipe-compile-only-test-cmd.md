---
id: infrastructure.recipe-compile-only-test-cmd
title: Compile-only chunks: a zero-match gtest filter on the unit-test binary builds and exits 0 without running a scenario
kind: recipe
area: infrastructure
topics: [code-worker, tests, build]
sources: ["tools/llm-bench/bin/testcmd.sh", "tools/llm-bench/worker.sh", "CMakeLists.txt", "#604"]
paths: [tools/llm-bench/bin/testcmd.sh, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-13 0f6ba701 kb-core-infra-deferred-3893c
status: draft
---
For a code_worker chunk whose change is measurement-only (or otherwise not worth running a minutes-long scenario), set test_cmd to the unit-test binary's environment variable TESTS with a gtest filter argument that matches no tests: `TESTS --gtest_filter=-*`. It compiles, runs zero tests and exits 0.

Mechanics on staging: testcmd.sh builds the work tree BEFORE running test_cmd (:19-25), and `timeout 600` (:35) wraps only the command, so the build is not subject to the 600 s kill. worker.sh derives the kind from the test_cmd text: containing the unit-test variable -> kind=unit -> builds the game_tests target (the game's libraries plus the files carrying a unit-test block, CMakeLists.txt:278-309); a command with neither that variable nor GAME nor --scenario is kind=plain and builds nothing (worker.sh:113-117, 191-194; testcmd.sh:14-15). The re-configure step at testcmd.sh:20-25 exists because game_tests' sources are found at configure time (#2214).

Spec consequences: state "no new tests" explicitly; spec_lint's warning that test_cmd does not select a scenario, and a must_fail suggestion, are expected for compile-only - they are warnings, not refusals.
