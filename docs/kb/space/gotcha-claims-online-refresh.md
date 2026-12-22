---
id: space.gotcha-claims-online-refresh
title: "An online-team Claims_Update refreshes lastSeen, so chained decay checks must remake the claim"
kind: gotcha
area: space
topics: [claims, tests, multiplayer]
sources: ["src/space/claims.cpp:Claims_Update", "src/space/hostserver.cpp", "#3553"]
paths: [src/space/claims.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-triage-set6
status: draft
---
`Claims_Update(teamsOnline, now)` sets `lastSeen = now` on every claim whose team is online, before the decay test.
A test that checks "online keeps the claim" and then "offline decays it" at the same `now` gets 0 removed on the second
check. Call `Claims_Reset()` and `Claims_Make` again between the checks, as
`TEST(HostClaims, TheHostsOwnTeamCountsOnlineForDecay)` does.
