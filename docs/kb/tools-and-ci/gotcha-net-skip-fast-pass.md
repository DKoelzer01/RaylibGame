---
id: tools-and-ci.gotcha-net-skip-fast-pass
title: A fast PASS of a net scenario on the runner is a SKIP build, not a passing test
kind: gotcha
area: tools-and-ci
topics: [scenarios, netcode, ci]
sources: ["proposal #1623", "tests/scenarios/net_ruin_cache.cpp", "src/space/hostserver.cpp:HostLog", "src/engine/netproto.cpp:NetByeText", "run 4043-gns-reverify"]
paths: [tests/scenarios, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1623
status: draft
---
A net scenario whose build lacks GameNetworkingSockets takes a SKIP branch: `if (!Host_Listening())` logs one passing check ("SKIP: not listening (a build without GameNetworkingSockets)"), sets S.skip and returns true, so the run reports tests_pass while checking nothing. Every later step of the same file opens `if (S.skip) return true;` (tests/scenarios/net_ruin_cache.cpp; 28 further scenario files, plus the shared helper magic_spell_players.h, carry the identical branch), so such a build passes vacuously. A real run is told apart by the host's session lines: on a client disconnect HostLog prints "connection %u (session %u) left" (src/space/hostserver.cpp:HostLog; NetByeText's Quit case, src/engine/netproto.cpp); the SKIP path never calls NetClient_Connect, so no session line exists. direct_test records only the output tail, so session lines plus tests_pass are the observable evidence.
