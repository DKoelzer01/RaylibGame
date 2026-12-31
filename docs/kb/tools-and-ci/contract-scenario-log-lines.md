---
id: tools-and-ci.contract-scenario-log-lines
title: Scenario stdout metric and heartbeat line formats
kind: contract
area: tools-and-ci
topics: [scenarios, runner, logs]
sources: [src/space/scenario.cpp:ScenarioCtx::metric, src/space/scenario.cpp:Scenario_Frame, src/space/scenario.cpp:Scenario_Loading, tools/ci/taa_log_extract.sh, "#3519", "kb proposal #1883"]
paths: [src/space/scenario.cpp, tools/ci/taa_log_extract.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 kb-tools-batch4
status: draft
---
A scenario prints these lines to stdout, which the runner keeps in its step logs:
- Metric: `scenario: metric <name> = <value> <unit>`, one per `c.metric` call (`ScenarioCtx::metric`).
- Heartbeat, about every 5 s: `scenario: <name> heartbeat: step N/M '<step>' t=X s (sim Y s, Z s of it held by world work, wall W s)`, with `, waiting for <what>` appended when the step waits.
- Heartbeat on a loading screen: `scenario: <name> heartbeat: a loading screen during step N/M '<step>' (wall W s)`.
- A step that passes its deadline fails with a reason that says `(not counting X s held by world work)` when world work held it.

`tools/ci/taa_log_extract.sh <log>` pulls only the lines matching `scenario: metric converged: worst` or `held by world work`, with line numbers; it is not a general metric reader. `tools/ci/mark_failures.sh` reads the same logs for `-> FAIL` lines. A change to these formats updates `tools/ci/taa_log_extract.sh` and `tools/ci/taa_log_extract.tests.sh`.
