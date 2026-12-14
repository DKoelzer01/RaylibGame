---
id: tools-and-ci.recipe-planted-fail-test-cmd
title: test_cmd for a scenario that must FAIL: redirect the planted run, only PASS lines reach the log
kind: recipe
area: tools-and-ci
topics: [code_worker, ci, scenarios, testing]
sources: ["tools/llm-bench/bin/testcmd.sh", "tools/ci/planted_failures.sh", "#3715"]
paths: ["tools/ci/planted_failures.sh"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
testcmd.sh (KIND scenario/mixed) derives the job verdict after test_cmd: with no results.json under /run/scenario-out it greps /run/test-last.log for `^scenario: .* -> (PASS|FAIL)` - ANY FAIL line fails the job, zero verdict lines fails it too. A test_cmd running a scenario expected to FAIL (a planted fault, #3715) must redirect that run to a temp log and assert the FAIL line itself, plus a crash check on the exit status. Only runs expected to PASS may print to the log.

The pattern that worked (#3715 slice 2): run tools/ci/test_planted_failures.sh first, then per fault/scenario pair run the game normally (PASS lines may reach the log) and the planted run redirected, asserting the FAIL line; exit on an accumulated ok flag.
