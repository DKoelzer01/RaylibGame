---
id: tools-and-ci.invariant-no-pr-trigger-on-runner
title: The self-hosted workflow never runs on a pull_request trigger
kind: invariant
area: tools-and-ci
topics: [runner, security, workflows]
sources: [.github/workflows/selfhosted.yml, .github/CI.md#Rules for workflow changes, .github/CODEOWNERS, "#1016"]
paths: [.github/workflows/selfhosted.yml, .github/CODEOWNERS]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
`.github/workflows/selfhosted.yml` triggers only on a push to `develop`, the nightly schedule and
`workflow_dispatch`. No workflow that uses the `raylibgame-linux` runner labels may add `pull_request` or
`pull_request_target`.

Why: the runner is a machine in the user's home. A PR trigger would run whatever code a PR (a fork's included)
carries on it. A dispatch can only be started by someone with write access.

If broken: anyone who can open a PR can run code on deweyserver's GPU containers and read what the runner's token and
the shared `ci-persist` folder expose.

Kept by: `.github/` in `.github/CODEOWNERS` (the owner reviews every workflow change); the rules list in
`.github/CI.md` (also: pin actions by full commit SHA, minimal `permissions`). PR-triggered work belongs in
`pr-checks.yml` on GitHub's runners.
