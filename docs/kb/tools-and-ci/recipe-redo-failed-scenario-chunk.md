---
id: tools-and-ci.recipe-redo-failed-scenario-chunk
title: "Recipe: redoing a failed code_worker scenario chunk - harden the spec, don't re-diagnose the tail"
kind: recipe
area: tools-and-ci
topics: [code_worker, scenarios, test_output_tail, runner]
sources: [src/space/scenario.h:ScenarioCtx, src/space/scenario.cpp:Record, tools/ci/save_summary.sh, tools/llm-bench/bin/testcmd.sh, "tools-and-ci.gotcha-test-output-tail-is-raw-log-tail", "tools-and-ci.gotcha-code-worker-runs-scenarios", "tools-and-ci.recipe-scenario-ab-env-switch-evidence", "#1796", "kb proposal #1851"]
paths: [src/space/scenario.cpp, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-18 ed500e70 lw26-kb-tci-cards-r145
status: draft
---
When a code_worker scenario job ends `tests_fail` but the run completed (world ready, steps ran to their deadlines, no crash, capture kept), the failing check line is usually unrecoverable from the job result: `test_output_tail` is the last 25 lines of the raw log (tools-and-ci.gotcha-test-output-tail-is-raw-log-tail), the full results.json check lines stay in the runner's temp dir and no MCP tool serves them (tools/ci/save_summary.sh extracts only name, verdict, reason and times into the saved summary), and scenario_history holds no entry for a scenario that never ran on CI (confirmed: it returns empty `matches`/`runs` for an unknown name). Re-diagnosing from the tail wastes the budget.

Do instead:
1. Verify the logic by reading the diff and the asserted code - that the state the check asserts really holds.
2. Harden the spec so the next failure names itself: raise `s.timeout` and the per-step deadlines (ScenarioDef in src/space/scenario.h; cold full-planet world generation alone takes minutes on a worker machine, tools-and-ci.recipe-scenario-ab-env-switch-evidence), add a TextFormat detail string to every `c.check` (ScenarioCtx::check takes `detail`, printed by Record in src/space/scenario.cpp), and add a `c.note` diagnostic at the setup point (kept in results.json).
3. If the run cannot finish inside the `timeout 600` test_cmd wrapper, switch test_cmd to build-only per tools-and-ci.gotcha-code-worker-runs-scenarios.

Provenance: applied in the #1796 aim-hook redo (run aim-hook-1796b) after job 20261217-204019182-5581 failed with all four steps apparently completed (session record; the job id is not checkable against the repo).
