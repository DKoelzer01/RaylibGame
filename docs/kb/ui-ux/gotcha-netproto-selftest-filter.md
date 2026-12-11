---
id: ui-ux.gotcha-netproto-selftest-filter
title: A gtest filter cannot select the per-message checks inside NetProto_Test()
kind: gotcha
area: ui-ux
topics: [netproto, tests]
sources: [src/engine/netproto.cpp:NetProto_Test, src/engine/netproto.cpp:RoundTrip, "TEST(NetProto, SelfTestEveryMessageRoundTrips)"]
paths: [src/engine/netproto.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
netproto.cpp checks a message's wire behaviour in two places. `NetProto_Test()` holds the per-message `check(RoundTrip(a, b, ...) && ..., "label")` lines and runs outside the `RAYLIBGAME_UNIT_TESTS` block; the only gtest reaching it is `NetProto.SelfTestEveryMessageRoundTrips`. A spec that adds a check there is run by a `NetProto*` filter but NOT by a filter naming a new test.

To give a protocol change a test with its own filter, add a TEST in the `RAYLIBGAME_UNIT_TESTS` block: `RoundTrip` is a file-local template (anonymous namespace) and is callable from it. `NetProto.TheLargestValueEachSenderWritesReadsBack` is the test to extend when a sender writes a larger value; its MsgGearBench lines pin ops 1 and 2 and field sizes only (unverified whether that changed with ops 5 and 6).
