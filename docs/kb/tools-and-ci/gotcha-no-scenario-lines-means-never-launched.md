---
id: tools-and-ci.gotcha-no-scenario-lines-means-never-launched
title: "A timeout-killed scenario run with no 'scenario:' lines means the game never launched: the budget went to the build"
kind: gotcha
area: tools-and-ci
topics: [scenarios, timeouts, code_worker, runner]
sources: [src/space/scenario.cpp:Scenario_PrepareArgs, tools/llm-bench/run.sh, tools/llm-bench/bin/testcmd.sh, "#4182", "#3893"]
paths: [src/space/scenario.cpp, tools/llm-bench/run.sh, tools/llm-bench/bin/testcmd.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 1782d839 kb-ci-gotchas-3893-t
status: draft
---
Symptom: an outer timeout kills a scenario run (exit 124); the log holds build output but no line starting 'scenario:', while the same scenario passes elsewhere. Cause: the wall budget covers queue, build and test: tools/llm-bench/run.sh measures wall_s from before the agent, and tools/llm-bench/bin/testcmd.sh builds first, then wraps the test command in its own timeout; on a loaded runner the build alone can take many minutes. A started process always leaves scenario lines: Scenario_PrepareArgs in src/space/scenario.cpp sets stdout unbuffered and prints 'scenario: NAME (file) -> runDir' and 'scenario: args ...' before the world builds, and creates the run dir (default: the system temp dir, raylibgame_scenarios/<stamp>). What to do: zero scenario lines means the binary never launched, so the limit went to the build; compare wall_s (build included) with the timeout before concluding the scenario hung, and read the run dir's timestamp as the game start.
