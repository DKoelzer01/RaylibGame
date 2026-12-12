---
id: tools-and-ci.gotcha-must-fail-tooling-tests
title: must_fail_on_base cannot check tooling tests outside tests/ or a RAYLIBGAME_UNIT_TESTS block
kind: gotcha
area: tools-and-ci
topics: [code_worker, must_fail, mergebot]
sources: [tools/llm-bench/bin/mustfail.sh, tools/mergebot/test_mergebot.py]
paths: [tools/llm-bench/bin/mustfail.sh, tools/mergebot/test_mergebot.py]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`must_fail_on_base` applies only "the test part of the diff": files under `tests/`, or additions inside a file's
`RAYLIBGAME_UNIT_TESTS` block; otherwise `tools/llm-bench/bin/mustfail.sh` exits 12 ("no test hunks"). A tooling test such
as `tools/mergebot/test_mergebot.py` is neither, so the flag cannot check a chunk that adds a test there. Leave it off and
argue by reasoning that the new test fails on base (for example a new test class does not exist there, so unittest raises
an identifier error).

`test_mergebot.py` is run by no CI workflow, only by hand on deweyserver. Its `unittest.main()` reads argv, so pass a class
name to select one class.
