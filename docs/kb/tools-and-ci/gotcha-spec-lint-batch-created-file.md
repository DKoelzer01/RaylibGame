---
id: tools-and-ci.gotcha-spec-lint-batch-created-file
title: "A batch chunk editing a file an earlier chunk creates passes spec_lint only if its spec uses the word create with the file name"
kind: gotcha
area: tools-and-ci
topics: [code_worker, specs, batches]
sources: ["#1258", "tools/llm-bench/bin/testcmd.sh", "tools/llm-bench/bin/mustfail.sh", "spec_lint probe runs"]
paths: [tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mustfail.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 6dab590d kb-tools-batch2
status: draft
---
spec_lint's files rule fails every file not on the base branch unless the spec says the file gets created; its fail
detail suggests the phrase 'create <basename>'. Batch context without that word fails too ('the previous chunk of this
batch made it'). What passes (probed 2026-12-22): 'an earlier chunk of this batch creates <path>; this job only
appends', or '<path> is not on staging: an earlier chunk creates it; if it is missing, create <basename>'. So the two
chunks need not be merged: chunks run in submit order on top of earlier results. Merge them when they share more than
the file. The phrase is needed once per file (session-claim, 2026-12-21): "Create src/a.h and src/a.cpp" passed for a.h only. A create-and-test chunk may set must_fail_on_base=true: the test-only hunk on the base lacks the file, so the base check fails to build there, which mustfail.sh counts as the test failing (build only; see tools-and-ci.gotcha-must-fail-on-base-new-symbols). A chunk adding no test code can use a game_tests run whose gtest filter matches nothing as a compile check: gtest exits 0 on an empty selection, and testcmd.sh re-runs cmake first, picking up an earlier chunk's first test block.
