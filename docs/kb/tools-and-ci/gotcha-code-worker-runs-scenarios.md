---
id: tools-and-ci.gotcha-code-worker-runs-scenarios
title: code_worker can build and run a scenario test_cmd, but a command that runs no test is refused
kind: gotcha
area: tools-and-ci
topics: [code_worker, scenarios, specs]
sources: ["tools/llm-bench/bin/testcmd.sh", "CMakeLists.txt tests/scenarios glob", "#2926", "#2137"]
paths: [tools/llm-bench/bin/testcmd.sh, CMakeLists.txt, src/space/scenario.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
The older delegate rule "code_worker never compiles scenario files" (kb proposal #25, docs/protocol.md) is stale: a
test_cmd of the form `$GAME --seed 42 --scenario area/name` is a supported check. In `testcmd.sh` a command with $GAME
and a scenario is KIND scenario or mixed: it does the full game build (the scenario .cpp files are globbed into the game
exe), takes a shared lock on the GPU lock file, runs the command, and takes the verdict from `results.json` under
/run/scenario-out, or from log lines `scenario: <name> -> PASS|FAIL`; a single-name run exits 0 even on FAIL (#2137), so
the file decides. Per the delegate that observed it (2026-12-09, not re-run): the command runs under `timeout 600`, so a
scenario's own timeout must fit (planet scenarios took 30-350 s), `c.grab` is a no-op without rendering so grab-based
scenarios are safe headless, and a test_cmd that runs no test (`--help`, `--scenario-list`, `--version`) is refused (#2926):
give the chunk a real scenario or unit test.
