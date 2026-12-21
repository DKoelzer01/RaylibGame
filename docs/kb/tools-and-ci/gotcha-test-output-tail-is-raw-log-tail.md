---
id: tools-and-ci.gotcha-test-output-tail-is-raw-log-tail
title: "code_worker_status test_output_tail carries the raw log tail, not the scenario's failing check lines"
kind: gotcha
area: tools-and-ci
topics: [code_worker, scenarios, test_output_tail, runner]
sources: [tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp, "#2899"]
paths: [tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 482c47f7 kb-wordcount-recipe-fix-3893
status: draft
---
Symptom: a code_worker job whose test_cmd ran a scenario comes back tests_fail and its test_output_tail shows only heartbeats, budget lines and bench noise, ending with the 'scenario: results' line - no failing check. Cause: worker.sh builds test_output_tail from the last 25 lines of the raw test log, and the game prints each check the moment it runs (Record in src/space/scenario.cpp), so a failing 'scenario: check ... FAIL' line survives only when the run ends within 25 lines of it. The results.json and capture stay in the runner's temp dir, served by no MCP tool, and scenario_history holds no entry for a scenario that never passed. What to do: diagnose from the diff and code reading, or rerun with the log captured - testcmd.sh's own stdout does grep the failing check lines, but it is saved separately, not as test_output_tail. See tools-and-ci.gotcha-testcmd-counts-verdicts-on-exit-0.
