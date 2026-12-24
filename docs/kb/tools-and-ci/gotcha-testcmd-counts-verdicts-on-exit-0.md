---
id: tools-and-ci.gotcha-testcmd-counts-verdicts-on-exit-0
title: "testcmd.sh counts scenario verdicts only on exit 0; a killed run leaves only the log tail"
kind: gotcha
area: tools-and-ci
topics: [code_worker, scenarios, timeouts, test_cmd]
sources: [tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp:Scenario_Frame, src/space/scenario.cpp:Scenario_PrepareArgs, src/space/scenario.cpp:WriteResults, "#4089", "#3893"]
paths: [tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ec8041b1 kb-ci-gotchas-3893-n
status: draft
---
Symptom: a probe job whose test_cmd wraps the game in an inner timeout comes back tests_fail with no verdict parsed, and the job status alone does not say whether the scenario passed before it was killed. Cause: tools/llm-bench/bin/testcmd.sh gates the verdict counting (the results.json files under /run/scenario-out, or failing that the scenario verdict lines in the log) on the test command exiting 0; a run killed by timeout exits 124, so nothing is inspected and the status reflects only the exit code. What to do: read the test output tail testcmd.sh prints. It holds the scenario heartbeat lines (src/space/scenario.cpp:Scenario_Frame), and the game already wrote a RUNNING results.json at startup (Scenario_PrepareArgs calls WriteResults), so that tail plus the run dir is the only record of progress and timing. See tools-and-ci.subsystem-code-worker-test-cmd for the exit-0 verdict path.
