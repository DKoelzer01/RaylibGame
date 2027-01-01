---
id: tools-and-ci.gotcha-gtest-skip-passes-test-cmd
title: "A skipped unit test exits 0, so a test_cmd passes without testing anything"
kind: gotcha
area: tools-and-ci
topics: [code_worker, test_cmd, unit-tests]
sources: [tools/llm-bench/bin/testcmd.sh, "src/engine/llm/llm_tokenizer.cpp:GoldenLoad"]
paths: [tools/llm-bench/bin/testcmd.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
GTEST_SKIP leaves the exit status 0: a test that skips because a file is missing (TokGolden reads tests/golden/tokenizer_qwen3.json relative to the cwd) looks passed. To require a real pass of one test, run it with --gtest_brief=1 and `grep -q '\[  PASSED  \] 1 test'` (a skip prints "0 tests"). testcmd.sh exports TESTS as an absolute path, so a test_cmd may cd into a temp dir holding the input file and run "$TESTS" there.
