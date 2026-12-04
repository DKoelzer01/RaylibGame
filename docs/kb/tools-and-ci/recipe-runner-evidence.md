---
id: tools-and-ci.recipe-runner-evidence
title: Getting runner evidence for a PR
kind: recipe
area: tools-and-ci
topics: [runner, evidence, dispatch, pr]
sources: [.claude/skills/runner-check/SKILL.md, .github/workflows/selfhosted.yml, tools/ci/ci_plan.sh, tools/mergebot/mergebot.py:runner_state, docs/notes/testing.md, "#1165", "#2117", "#2468", "#2706"]
paths: [.claude/skills/runner-check/SKILL.md, .github/workflows/selfhosted.yml, tools/ci/ci_plan.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
Use this when a PR's proof is a headless scenario, the GPU bit-exact check, or a server or join test.

1. **Batch your changes first.** A newer dispatch on the same branch cancels the older run (#2117). Push the branch.
2. **Start the run and wait in the background:**
   `bash .claude/skills/runner-check/scripts/runner_check.sh <branch> --dispatch` with `run_in_background: true`. It
   waits up to 60 min; its exit is what wakes the session (#2468). Take the next queue item meanwhile; do not start a
   second waiter. By hand: `gh workflow run selfhosted.yml -r <branch>` (tier `auto` gives the affected tier on a
   feature branch).
3. **Need a scenario the map does not select?** Pass `-f extra_scenarios=<name,name>`, or `-f tier=batch` for every
   runner scenario. `-f regression=headless` only when the coordinator asks.
4. **Read the result** by exit code: 0 green; 3 red with known failures only (fine: name the issues); 1 red with NEW
   failures (diagnose, or file an issue); 4 still running after 60 min (rerun with `--run <id>`). For a finished run
   `ci_summary(run=<id>)` or `ci_summary(branch=...)` gives the same marks with no log download;
   `scenario_history(name)` shows whether a failure is new for that scenario.
5. **Put the run link and the verdict in the PR body.** Label the PR `ready`, plus `runner-evidence` when the run
   must gate the merge on a base that is not on the merge train (`tools-and-ci.merge-train`).
6. **After a later push** the evidence must be on the new head, unless the only new commits are merges of the base
   (the bot accepts the earlier run then).

Traps:
- The same commit dispatched twice in the affected tier repeats the first verdict without running; pass
  `-f force=true` to rerun (`tools-and-ci.selfhosted-workflow`).
- A new scenario with a visual, light, fx, perf or local tag never runs on the runner: its evidence is a PC capture.
- Timeouts while the runner is loaded are not evidence of a slow scenario
  (`tools-and-ci.runner-slots-and-locks`).
- The run tests the branch as pushed, not merged with staging: merge the base in first when staging moved under
  files you touch.

Do not: label `ready` on a run that is still going; quote a run id you did not see printed.
