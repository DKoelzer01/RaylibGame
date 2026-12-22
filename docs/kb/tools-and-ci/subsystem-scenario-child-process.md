---
id: tools-and-ci.subsystem-scenario-child-process
title: "Multi-scenario runs: the child process wrapper, its time cap and what a killed child reports"
kind: subsystem
area: tools-and-ci
topics: [scenarios, timeouts, ci]
sources: ["src/space/scenarioproc.cpp:ScenarioProc_Run", "src/space/scenario.cpp:RunMany", "#3186", "kb proposal 2040"]
paths: [src/space/scenarioproc.cpp, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
RunMany (scenario.cpp) starts each scenario in its own game process through ScenarioProc_Run with a cap of `timeout x WallFactor() + 240` s; scenarioab.cpp uses the same wrapper with 900 s. It lives in scenarioproc.cpp because windows.h and raylib.h clash, so change kill behaviour there.

- Linux: `timeout -k 10 <whole s> <cmdline>` through std::system: SIGTERM at the cap, SIGKILL 10 s later. Exit 124 or 137 becomes -2; other codes pass through.
- Windows: CreateProcessA at below-normal priority; on WAIT_TIMEOUT it calls TerminateProcess and returns -2. -1 means it could not start.

RunMany synthesizes a TIMEOUT (rc -2) or ERROR verdict only when the child left NO results.json. A child writes one with verdict RUNNING as soon as its run is set up, so a child killed after that keeps RUNNING in the combined file unless something rewrote it; the console line still says FAIL. mark_failures.sh counts a RUNNING file as a failure.

Inside the child, a watchdog thread is the earlier backstop: no frame for max(120, timeout x WallFactor()) s writes TIMEOUT naming the step and last note, then exits 3.

The pure helpers (ScenarioProc_TimeoutCmd, ScenarioProc_ClassifyExit) have unit tests in scenarioproc.cpp.
