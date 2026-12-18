---
id: tools-and-ci.gotcha-hosted-pr-runs-invisible-to-delegates
title: Hosted PR-check runs are invisible to delegate CI tools
kind: gotcha
area: tools-and-ci
topics: [ci, delegates, hosted, triage, scenarios]
sources: [tools/ci/nogl_scenarios.sh, .github/workflows/selfhosted.yml, docs/delegates/allowlist.md, "#1476"]
paths: [tools/ci/nogl_scenarios.sh, docs/delegates/allowlist.md, .github/workflows/pr-checks.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-15 e22ca0e8 kb-ci-gotchas-3893-v
status: draft
---
ci_summary and scenario_history read only self-hosted runner runs; the hosted PR-check system (pr-checks.yml, card tools-and-ci.hosted-ci) has no reader in the delegate identity's tool list: gh_ci_summary, which other tools' help names for PR CI, is absent, and docs/delegates/allowlist.md defines the set a delegate gets. So a triage delegate cannot read a hosted run's log or per-job results, and cannot cross-check a Null-GL shard failure on the runner either: the affected tier subtracts the nogl selection (tools/ci/nogl_scenarios.sh, card tools-and-ci.nogl-shards), so those scenarios never appear in self-hosted PR runs and scenario_history holds no PR-branch verdicts for them. What remains: scenario_history for the scenario on staging and other branches, tools/ci/known_failures.txt, and the merge state of sibling PRs of the same day. Check the delegate's own tool list before concluding a CI tool is missing.
