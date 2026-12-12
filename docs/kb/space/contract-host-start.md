---
id: space.contract-host-start
title: Host_Start is the only host-role entry: host-only registrations belong inside it
kind: contract
area: space
topics: [multiplayer, host, registration]
sources: [src/engine/hostserver.cpp:Host_Start, "#591"]
paths: [src/engine/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**Contract.** `Host_Start` (`src/engine/hostserver.cpp`) is the only place that sets `gNetRole = NetRole::Host`; clients and offline play never execute it. Host-only registrations belong inside it, at file scope after the anonymous namespace: the hooks `ConjuredField_SetSink`, `gFactoryDeliver`, `gSameTeam`, `gRemoteShotHit` and `gInOwnerTeamClaim` are all registered there. A host-only callback registered anywhere else (a plot step, a UI handler, a load path) also runs in single-player and on clients, breaking the guarantee that single-player and client simulations stay bit-identical. To give the host a new hook, register it in `Host_Start` and guard the call site with a role check.
