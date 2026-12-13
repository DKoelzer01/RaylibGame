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
For a code_worker chunk whose change is measurement-only (or otherwise not worth running a minutes-long scenario), set test_cmd to `$TESTS --gtest_filter=-*` (testcmd.sh exports TESTS as the game_tests path, :33; the filter matches no tests). It compiles, runs zero tests and exits 0. But a zero-match filter does not count the chunk as run: the worker harness then leaves the chunk out of the batch result with status `no_tests_ran` (a harness-side status; the string appears nowhere in the repo's code), even for a comment-only or doc-only change. Keep the zero-match trick only where no_tests_ran is acceptable; otherwise give test_cmd a filter that matches at least one existing test (e.g. `$TESTS --gtest_filter=TokLoad.*`, which matches the TokLoad tests in the unit-test block of src/engine/llm/llm_tokenizer.cpp).

Mechanics on staging: testcmd.sh builds the work tree BEFORE running test_cmd (:19-25), and `timeout 600` (:35) wraps only the command, so the build is not subject to the 600 s kill. worker.sh derives the kind from the test_cmd text: containing the unit-test variable -> kind=unit -> builds the game_tests target (the game's libraries plus the files carrying a unit-test block, CMakeLists.txt:278-309); a command with neither that variable nor GAME nor --scenario is kind=plain and builds nothing (worker.sh:113-117, 191-194; testcmd.sh:14-15). The re-configure step at testcmd.sh:20-25 exists because game_tests' sources are found at configure time (#2214).

Spec consequence: state "no new tests" explicitly in the spec.
