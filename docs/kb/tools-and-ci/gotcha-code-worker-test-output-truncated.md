---
id: tools-and-ci.gotcha-code-worker-test-output-truncated
title: "The code_worker agent sees only the end of a test run's output"
kind: gotcha
area: tools-and-ci
topics: [code_worker, test_cmd, specs]
sources: [tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mini_agent.py, tools/llm-bench/worker.sh]
paths: [tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mini_agent.py, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
testcmd.sh prints only the last 30 lines of the test log (after up to 10 verdict or failed-check lines), and mini_agent.py's t_test keeps only the last 3500 characters of that. A value the agent must read from a run (a computed digest, an expected number) has to be printed at the END of the test command's output, or it is cut off. A failed build shows BUILD FAILED and up to 25 error lines instead. KIND (which build runs) is matched case-sensitively: see tools-and-ci.subsystem-code-worker-test-cmd.
