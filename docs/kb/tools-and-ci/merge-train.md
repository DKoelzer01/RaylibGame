---
id: tools-and-ci.merge-train
title: The merge train - one batch run per group of merges into staging
kind: subsystem
area: tools-and-ci
topics: [mergebot, merge-train, runner, staging]
sources: [tools/mergebot/mergebot.py:train, tools/mergebot/mergebot.py:judge_batch, tools/mergebot/mergebot.py:pick_culprit, tools/mergebot/mergebot.py:revert_pr, .github/CI.md, tools/ci/ci_plan.sh, "#2297", "#2315", "#2219"]
paths: [tools/mergebot/mergebot.py, tools/ci/ci_plan.sh, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
With `TRAIN=1` (reported on in the deployed bot; unverified) and the base in `TRAIN_BASES` (default `staging`), a `ready`
PR no longer waits for its own runner run: it merges on `CI ok` alone, and the runner tests the result.

How `mergebot.py:train` works, per base, each cycle:
1. If no `selfhosted.yml` run is queued or running on the base and its tip has no run yet (cancelled ones aside), it dispatches
   the workflow on the base with `tier=batch`. One run covers every PR merged since the last one.
2. When a dispatched run finishes, `judge_batch` reads its saved summary. Green, or red with known failures only: nothing to
   do; the workflow's `passed` job posts `self-hosted/passed` on the commit.
3. Red with a NEW failure: `pick_culprit` looks at the PRs merged since the last passed commit. It names one only when
   there is exactly one PR, or exactly one that touches `src/` or `resources/`. The result is posted to the board; with
   no earlier green batch it posts "batch red, no green baseline" and names nobody.
4. With `TRAIN_REVERT=1` (off) the bot would open a revert PR labelled `ready` through `revert_pr`.

Consequences for a session:
- A merged PR can still be found wrong an hour later by the batch run; the board message names it. Fix forward or
  revert through a PR.
- `runner-evidence` on a train base does not hold the merge (`guard_evidence` skips train bases). Run the scenario
  before labelling `ready` and put the run link in the PR body.
- The batch tier skips the slow and quarantined scenarios (`tools-and-ci.ci-tiers`); those are judged only by the
  nightly at 05:00 UTC.

The batch has no cron of its own: since #2315 the nightly is the workflow's only schedule, and batches come from the
train or a manual dispatch. `.github/CI.md` still describes a timed batch that "runs by itself"; the workflow file is
right.

Status: #2297 (merge-train trial for staging) is open; whether the trial has been judged is not known
here. Ask the coordinator before relying on the train for a risky change.

Do not: turn on `TRAIN_REVERT` or change `TRAIN_BASES` without the user's OK.
