---
id: tools-and-ci.gotcha-env-vars-baked-into-test-cmd
title: "Env vars for a probe job must be baked into test_cmd; the worker agent has no shell tool"
kind: gotcha
area: tools-and-ci
topics: [code_worker, scenarios, runner, test_cmd]
sources: [tools/llm-bench/bin/mini_agent.py, tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp, "#2526"]
paths: [tools/llm-bench/bin/mini_agent.py, tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 482c47f7 kb-ci-gotchas-3893-x
status: draft
---
The code worker agent has no shell tool: its tools are grep, read, edit, write, find, body, outline, test, done (tools/llm-bench/bin/mini_agent.py). For the same reason it cannot compute a value (a sha256, a generated id list): have the test print the computed value, let the agent paste it from the failing output and test again, within its test runs (--max-tests, default 4). Its write tool also refuses empty content. So an environment variable that should only affect one probe must be baked into the test_cmd string itself — VAR=1 ... or env -u VAR ... — because tools/llm-bench/bin/testcmd.sh runs the whole string as one bash -c command under a single outer timeout; a comma-separated scenario list in that command shares the one budget. After a test call the agent's read tool can inspect the captured log and results files: the scenario output directory nests results by scenario name, keeping slashes but turning each colon into an underscore, so world/ponds lands at world/ponds/results.json (runDir in src/space/scenario.cpp). For comparing two settings prefer the runner's --scenario-ab over a probe job (recipe-scenario-ab-env-switch-evidence); KIND labeling and verdict parsing are in subsystem-code-worker-test-cmd.
