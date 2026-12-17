---
id: tools-and-ci.gotcha-scenario-exit-sigsegv
title: "Scenario exit SIGSEGV: a scenario that finishes with streaming jobs still running can crash after the verdict"
kind: gotcha
area: tools-and-ci
topics: [scenarios, jobs, crashes, exit]
sources: [tests/scenarios/playtest_died_stall.cpp, src/space/scenario.cpp:Scenario_Frame, src/engine/world.cpp:WorldIdle, .github/workflows/selfhosted.yml, "#2833", "#3099"]
paths: [src/space/scenario.cpp, src/engine/world.cpp, tests/scenarios/playtest_died_stall.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ec8041b1 kb-ci-gotchas-3893-o
status: draft
---
Symptom: a scenario writes its PASS results.json, then the process dumps core at exit - a terrain streaming worker SIGSEGVs after the verdict. Cause: Scenario_Frame (src/space/scenario.cpp) calls Finish only after the last step returns true, and nothing quiesces the job pool at exit (the crash is recorded in tests/scenarios/playtest_died_stall.cpp). Mitigation, that file's pattern: make the LAST step keep stepping until WorldIdle() (src/engine/world.cpp: generationStart < 0.0 && PipelineIdle()) holds, or a ~600-frame cap is hit. While the world is not idle Scenario_Frame holds the step clock, so the cap bounds the drain and the scenario's wall timeout bounds a hang. Tag such a scenario { "playtest", "local" }: the runner selects only by the tag lists in .github/workflows/selfhosted.yml, and check 5 exempts a scenario carrying a local-only tag (tools-and-ci.gotcha-unlisted-tag-never-runs). Quiescing the job pool at exit (src/space/main.cpp) is the real fix.
