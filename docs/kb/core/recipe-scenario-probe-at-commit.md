---
id: core.recipe-scenario-probe-at-commit
title: Measure a scenario at an arbitrary commit with comment-only probe jobs
kind: recipe
area: core
topics: [tests, scenarios, code-worker, bisect]
sources: ["src/space/scenario.cpp", "tools/llm-bench/worker.sh", "#1693", "#4573"]
paths: [src/space/scenario.cpp, tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1693
status: draft
---
Measuring a scenario's metric values at an old commit without git history in the work tree: one code_worker job per base commit, base = the sha to probe, its spec appending one comment line at EOF of the scenario's test file (tests/scenarios/<name>.cpp). An empty diff is rejected (status no_change), so the line must be non-empty; a comment-only change is behaviour-neutral. The job's test_cmd runs the scenario through the game binary with --scenario <name> --scenario-no-record; --scenario-no-record sets R.record = false (src/space/scenario.cpp flag parse). must_fail_on_base=false: a scenario that fails at an old commit still returns its numbers.

Different bases cannot share a batch: worker.sh writes the first chunk's base into the batch folder, and every later chunk of that batch runs on the batch head, ignoring its own base argument (tools/llm-bench/worker.sh batch handling). One base per batch.

The numbers arrive in the job result's test-output tail whether the run passes or fails: ScenarioCtx::check prints "scenario: check <name> = <value> ..." and ScenarioCtx::metric prints "scenario: metric <name> = <value> <unit>" (src/space/scenario.cpp), plus a per-scenario PASS/FAIL line and a final verdict line.

Probe bases come from ci_summary(run)'s head sha and scenario_history verdicts; a delegate's repo/ copy has no .git, so git log is unavailable there. Used by delegate cave-rock-growth-4573 (#4573): 4 probes at 50de8807, 2c3df99b, a4122cd1, bf80bbce, about 1500 s wall per probe round (unverified).
