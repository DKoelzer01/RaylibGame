---
id: tools-and-ci.gotcha-stale-running-verdict-in-scenario-history
title: "A hung runner job leaves a stale RUNNING verdict in scenario_history; cross-check it with ci_summary"
kind: gotcha
area: tools-and-ci
topics: [scenarios, runner, ci-triage, timeouts]
sources: [src/space/scenario.cpp:WriteResults, tools/ci/save_summary.sh, tools-and-ci.contract-run-summaries, "run 49069950309", "run 48934425197", "#4058", "#3893"]
paths: [tools/ci/save_summary.sh, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 482c47f7 kb-ci-gotchas-3893-w
status: draft
---
The game writes each scenario's results.json with verdict RUNNING when the run starts (src/space/scenario.cpp:WriteResults, "a crash leaves this behind"). If the runner job then hangs and is killed, that file is never rewritten: tools/ci/save_summary.sh copies the verdict of every results.json into scenarios.tsv unchanged, so scenario_history keeps serving RUNNING for that run indefinitely. The same run's ci_summary instead lists synthesized still-RUNNING failure lines (save_summary.sh; see tools-and-ci.contract-run-summaries). Do not count a mass of RUNNING scenarios as per-scenario regressions: many sharing the message in one job means the job stalled, not a branch regression. A single scenario stuck at RUNNING while its siblings passed is its own hang. Before quoting a pass rate from scenario_history, cross-check its RUNNING verdicts against ci_summary for that run: the stale entry is not a pass and lowers the rate.
