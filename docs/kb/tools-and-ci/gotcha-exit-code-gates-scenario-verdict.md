---
id: tools-and-ci.gotcha-exit-code-gates-scenario-verdict
title: "A scenario run's exit code gates pass/fail: 0 = PASS or SKIP, 1 = any other verdict"
kind: gotcha
area: tools-and-ci
topics: [scenarios, exit-codes, ci, bash]
sources: [src/space/scenario.h, src/space/scenario.cpp, CLAUDE.md, "#2137", "#3224", "#4964", "kb proposal 2016"]
paths: [src/space/scenario.h, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 8750aac5 kb-cards-1222 (coordinator-22)
status: draft
---
A single-name scenario run's verdict is its process exit code: Scenario_Shutdown (src/space/scenario.h) returns 0 for a PASS or SKIP, or when no scenario ran (the --scenario flag absent), and 1 for any other verdict; a selection that matches no scenario exits 2, and the loading watchdog ends a hung run with 3. A script that gates on the exit code must not put a pipe between the game and the status check: a pipe hides the left side's code, so read PIPESTATUS[0] or redirect the output and check $? (tools-and-ci.gotcha-busybox-bash). Gate every run on the build's exit code and check the log for FAILED too (CLAUDE.md). SKIP (software renderer, tools-and-ci.contract-scenario-skip-verdict) also exits 0: to tell it from PASS, read "verdict" in results.json. RunMany's children are judged by results.json, not by exit codes.
