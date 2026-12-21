---
id: ui-ux.gotcha-net-ruin-cache-flaky
title: net/ruin-cache is flaky on the runner (13/20): compare with staging before blaming your change
kind: gotcha
area: ui-ux
topics: [multiplayer, ci, scenarios]
sources: ["tests/scenarios/net_ruin_cache.cpp", "tools/ci/known_failures.txt", "#2072"]
paths: [tests/scenarios/net_ruin_cache.cpp, tools/ci/known_failures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-ui-build
status: draft
---
The scenario net/ruin-cache (tests/scenarios/net_ruin_cache.cpp:72) is flaky on the self-hosted runner: 13 of 20 recent runs passed (scenario_history, checked 2026-12-12). Staging failed it on two different checks: "bob's sword copy on the host" (2026-12-11) and "bob heard no refusal 5 s after asking without a crowbar" (2026-12-10); unrelated branches failed the same way. It is not in tools/ci/known_failures.txt.

When a run is red on it: check scenario_history for net/ruin-cache and compare with staging before blaming your change; the same checks fail on branches that do not touch net code.
