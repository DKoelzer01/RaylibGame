---
id: tools-and-ci.contract-scenario-verdict-consumers
title: "Where scenario verdicts are parsed: check each consumer when adding or changing a verdict value"
kind: contract
area: tools-and-ci
topics: [scenarios, verdicts, ci]
sources: ["src/space/scenario.cpp:RunMany", "tools/ci/mark_failures.sh", "tools/ci/nogl_scenarios.sh", "tools/llm-bench/bin/testcmd.sh", "kb proposal 1951", "#3435", "#4964"]
paths: [src/space/scenario.cpp, tools/ci/mark_failures.sh, tools/ci/nogl_scenarios.sh, tools/ci/gpu_compare.sh, tools/ci/save_summary.sh, tools/llm-bench/bin/testcmd.sh, tools/quiet.sh, src/space/scenarioreport.cpp, src/space/scenarioab.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
Verdicts are free strings (tools-and-ci.contract-scenario-skip-verdict): PASS, FAIL, TIMEOUT, ERROR, SKIP, and RUNNING while unfinished. Consumers, and what each does with a value that is not PASS:

| consumer | behaviour |
| --- | --- |
| scenario.cpp Finish | the capture-leak, load-timeout and bake gates re-judge only a PASS |
| scenario.cpp Scenario_Shutdown | exit 0 for PASS or SKIP, else 1; a recorded capture is kept unless PASS |
| scenario.cpp RunMany | PASS passed, SKIP neither, everything else prints `=== NAME FAIL` |
| scenarioab.cpp | non-PASS is reported as "did not pass" |
| scenarioreport.cpp | non-PASS is bucketed as failed, SKIP included |
| llm-bench testcmd.sh | any results.json other than PASS is bad, SKIP included; the log fallback counts only `-> PASS` / `-> FAIL` lines, none = exit 3 |
| nogl_scenarios.sh | counts `-> PASS` and `-> FAIL/TIMEOUT/ERROR`; the shard goes red when those do not add up to the picked scenarios, so a `-> SKIP` there is red |
| mark_failures.sh | lists `-> FAIL` lines and judges `=== NAME FAIL` lines; a RUNNING results.json counts as a failure; with a part's log missing, every results.json must say PASS (SKIP does not) |
| save_summary.sh | copies the string into scenarios.tsv |
| gpu_compare.sh | PASS = pass, SKIP = SKIP, anything else FAIL |
| quiet.sh | keeps PASS and FAIL lines; a SKIP line matches neither |

selfhosted.yml hands verdict judging to mark_failures.sh; its own greps match any `scenario: NAME -> ` line.

A net scenario's skip on a build without GameNetworkingSockets is NOT the SKIP verdict: it logs a passing check and ends PASS (tools-and-ci.gotcha-net-skip-fast-pass).
