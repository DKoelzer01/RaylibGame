---
id: tools-and-ci.switch-self-hosted-enabled
title: SELF_HOSTED_ENABLED and INTEGRATION_BRANCH - the repository variables of the runner workflow
kind: switch
area: tools-and-ci
topics: [runner, repository-variables, workflows]
sources: [.github/workflows/selfhosted.yml, .github/CI.md#Self-hosted (deweyserver), tools/ci/ci_plan.sh, "#1016", "#1870", "#1871"]
paths: [.github/workflows/selfhosted.yml, tools/ci/ci_plan.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
These are GitHub repository variables (`vars.*`), not environment variables of the game.

- **`SELF_HOSTED_ENABLED`**: every job of `selfhosted.yml` is skipped unless it is `true`. **Default: unset = off.**
  It is the kill switch for the runner: with it off, dispatches and the nightly start and do nothing.
- **`INTEGRATION_BRANCH`** (older name `NIGHTLY_BRANCH`): the branch a scheduled run builds and the base
  `ci_plan.sh` and `known_list.sh` compare against. **Default: `staging`.**

Their current values were not read (they need repository admin scope); the workflow's behaviour on 2026-12-04 (runs
execute, schedules build staging) fits `true` and `staging`.

Changing either is the user's or the coordinator's action in the repository settings, never a workflow edit. A
session that sees all runner jobs "skipped" checks this variable before debugging the workflow.

Stale text: a workflow comment says a schedule starts on the default branch "main"; the default branch is `staging`
(confirmed live by Infrastructure, 2026-12-04), so the nightly fires from staging's copy of the workflow.
