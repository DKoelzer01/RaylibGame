---
id: tools-and-ci.gotcha-scenario-timeout-is-sim-seconds
title: "Scenario timeouts are sim seconds; a hard wall timeout must come from an inner timeout in test_cmd"
kind: gotcha
area: tools-and-ci
topics: [scenarios, timeouts, code_worker, runner]
sources: [src/space/scenario.cpp, tools/llm-bench/bin/testcmd.sh, tools/llm-bench/worker.sh, "#1054", "#4089", "#3893"]
paths: [src/space/scenario.cpp, tools/llm-bench/bin/testcmd.sh, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4bb154e6 kb-ci-gotchas-3893-m
status: draft
---
The scenario timeout is SIM seconds at the fixed step dt, not wall time: on a loaded machine the simulation runs at a fraction of real time (comment above WallFactor in src/space/scenario.cpp). The wall-clock backstop is timeout times WallFactor() in the same file (default multiplier from RAYLIBGAME_SCENARIO_WALL_X), and the loading watchdog uses max(120 s, timeout times WallFactor()). So a run can last far longer in wall time than its timeout suggests; the code_worker harness wraps the command in an outer `timeout` (tools/llm-bench/bin/testcmd.sh). For a hard wall-clock limit, put an inner `timeout N` in test_cmd: `timeout 300 $GAME --scenario ...` is still labeled a scenario job (tools/llm-bench/worker.sh reads test_cmd to pick the kind) and killed at N wall seconds. Without it, a stalled perf probe ends on the sim timeout or wall backstop, not the requested wall limit.
