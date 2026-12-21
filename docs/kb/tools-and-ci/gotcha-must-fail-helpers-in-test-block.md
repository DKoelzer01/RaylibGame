---
id: tools-and-ci.gotcha-must-fail-helpers-in-test-block
title: "must_fail_on_base: new helpers inside the RAYLIBGAME_UNIT_TESTS block make the base-only run PASS"
kind: gotcha
area: tools-and-ci
topics: [code_worker, must_fail, unit-tests]
sources: [tools/llm-bench/bin/split_tests.py, tools/llm-bench/bin/mustfail.sh, tools/llm-bench/worker.sh, src/engine/llm/llm_train.cpp, "#3205"]
paths: [tools/llm-bench/bin/split_tests.py, tools/llm-bench/bin/mustfail.sh, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ec8041b1 kb-ci-gotchas-3893-o
status: draft
---
The base-only run of must_fail_on_base applies the diff's test part (tools/llm-bench/bin/split_tests.py): hunks of source files outside tests/ are kept if the first added line is at or after the file's first `#ifdef RAYLIBGAME_UNIT_TESTS` line. New helper functions added inside that block are test hunks the same way (src/engine/llm/llm_train.cpp keeps its whole unit-test section in one block). So a pure-addition chunk - new helpers plus tests verifying them, no fix - builds on the base and its tests pass: tools/llm-bench/bin/mustfail.sh exits 11 and tools/llm-bench/worker.sh reports test_passes_on_base ("NO: the new tests pass without the fix"), not the exit-10 "build only" case of tools-and-ci.gotcha-must-fail-on-base-new-symbols (there the test calls new symbols defined OUTSIDE the block, so the base build fails). The gate cannot work for a pure addition: set must_fail_on_base=false and say why in the report; the reviewer reads the diff.
