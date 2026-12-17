---
id: ui-ux.gotcha-gearbench-op-places
title: A new MsgGearBench op has to be accepted in four places, not one
kind: gotcha
area: ui-ux
topics: [multiplayer, gear, netproto]
sources: [src/engine/netproto.cpp:NetRead, src/space/netclient.cpp:NetClient_GearBench, src/space/gearbenchplay.cpp:GearBenchPlay_Apply, src/space/hostserver.cpp, "#3353", "#3354", "#3604"]
paths: [src/engine/netproto.cpp, src/space/netclient.cpp, src/space/gearbenchplay.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
Adding an op to `NetMsg::GearBench` (fields op/item/data/affix) means widening an op range check in each of:
1. `NetRead(NetReader&, MsgGearBench&)` in netproto.cpp: out-of-range op makes the message malformed (NetWrite needs no change).
2. `NetClient_GearBench` in netclient.cpp: a client-side range check that silently drops other ops before sending, so a joined player's click never reaches the host.
3. `GearBenchPlay_Apply` in gearbenchplay.cpp: refuses with "unknown bench action" (the string a test can assert), then dispatches per op.
4. The MsgGearBench lines in `NetProto_Test()` (see ui-ux.gotcha-netproto-selftest-filter).

The host (`case NetMsg::GearBench` in hostserver.cpp) passes op straight to `GearBenchPlay_Apply`: no change there. On staging the ranges were 1..6 (op 5 affix transfer #3604, op 6 socket #3354) at 2026-12-10; the NetClient and Apply ranges are literal numbers, so grep for them. A new layout also needs the kNetProtocol reservation (ui-ux.invariant-protocol-bump-reservation).
