---
id: tools-and-ci.gotcha-hosted-run-logs-unreadable
title: "A delegate cannot read a hosted PR-checks run's logs"
kind: gotcha
area: tools-and-ci
topics: [ci, delegates, hosted, triage]
sources: ["kb proposal #1683", docs/delegates/allowlist.md, src/space/main.cpp, "tools/ci/", "#1476"]
paths: [tools/ci/, docs/delegates/allowlist.md]
confidence: session-claim
supersedes: []
verified: 2026-12-17 0d272892 lw23-kb-card-1683
status: draft
---
`ci_summary(run=<hosted run id>)` refuses hosted PR-checks runs with "no saved summary ... use gh_ci_summary": only self-hosted runs whose summary was saved (a run started after 2026-11-22) are readable by a delegate. The named alternative does not help a delegate: gh_ci_summary and summarize_log are not in the delegate (delegate-N) tool list (docs/delegates/allowlist.md defines that set; tools/summarize_log.sh is on disk but a delegate has no shell), and scenario_history returns per-run verdict, wall time, branch and failure reason - not the check numbers a scenario prints. Two fallbacks work: a code_worker scenario probe on the branch head (test_cmd `"$GAME --seed 42 --scenario area/name"`; --seed is parsed in src/space/main.cpp, --scenario is handled by Scenario_PrepareArgs) puts the scenario's printed notes and metrics in the job's test output tail, and the coordinator (who has gh) can quote the log lines. Related: tools-and-ci.gotcha-hosted-pr-runs-invisible-to-delegates.
