---
id: tools-and-ci.gotcha-net-skip-fast-pass
title: A fast PASS of a net scenario on the runner is a SKIP build, not a passing test
kind: gotcha
area: tools-and-ci
topics: [scenarios, netcode, ci]
sources: ["tests/scenarios/net_parry_stagger.cpp", "tests/scenarios/net_creative_fly.cpp"]
paths: ["tests/scenarios"]
confidence: session-claim
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
The harness has no SKIP verdict: a net scenario that cannot run - a build without GameNetworkingSockets, so Host_Listening() is false - reports one passing check that says plainly "SKIP: ..." and passes (net_parry_stagger.cpp; net_creative_fly.cpp likewise).

Consequence for runner evidence: a net scenario that passes suspiciously fast may be a SKIP build, not a test that ran. Before counting a net PASS as evidence, check the log for its SKIP line.
