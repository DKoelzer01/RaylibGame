---
id: tools-and-ci.gotcha-must-fail-on-base-unit-test-includes
title: "must_fail_on_base - a test-only #include outside the RAYLIBGAME_UNIT_TESTS block fails the base-only build"
kind: gotcha
area: tools-and-ci
topics: [code_worker, must_fail, unit-tests]
sources: [tools/llm-bench/bin/split_tests.py, tools/llm-bench/bin/mustfail.sh, tests/unit/unit_helpers.h, src/engine/audioscene.cpp, "#2214", "#3893"]
paths: [tools/llm-bench/bin/split_tests.py, tools/llm-bench/bin/mustfail.sh, tests/unit/unit_helpers.h]
confidence: code-verified
supersedes: []
verified: 2026-12-14 c820c9f1 kb-tools-gotchas-3893m
status: draft
---
must_fail_on_base applies only the test part of a diff to the base: tools/llm-bench/bin/split_tests.py keeps a hunk of a file outside tests/ only when its first added line is at or after the file's first #ifdef RAYLIBGAME_UNIT_TESTS line. An #include a new test needs but the file does not otherwise include (for example cstdlib: tests/unit/unit_helpers.h provides only gtest, cstdio and string), added as a top-of-file hunk, is not in the test-only diff; the base-only build then compiles the test without the include and fails, so the job comes back build-fail-on-base (tools/llm-bench/bin/mustfail.sh exit 10) instead of proving the test fails without the fix. Convention: put test-only includes inside the block - src/engine/audioscene.cpp does so for cstdlib. See tools-and-ci.gotcha-must-fail-tooling-tests for the block-start rule.
