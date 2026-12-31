---
id: tools-and-ci.gotcha-scenario-list-exits-zero
title: "--scenario-list exits 0 even when nothing matches"
kind: gotcha
area: tools-and-ci
topics: [scenarios, exit-codes, ci]
sources: [src/space/scenario.cpp:Scenario_PrepareArgs, "kb proposal 2051"]
paths: [src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 8750aac5 kb-cards-1222 (coordinator-22)
status: draft
---
`--scenario-list [sel]` prints the matching scenarios and calls `std::exit(0)`, also when the selection matches nothing (Scenario_PrepareArgs, src/space/scenario.cpp). The run path exits 2 on no match. A test or CI step that gates on the list's exit code therefore passes vacuously.

To check that a scenario exists, match its name in the output (the name is the first column): `$GAME --scenario-list <name> | grep -q '^<name> '`. `sel` is comma-separated; each part is an exact name, `tag:<tag>` or `all`.
