---
id: ui-ux.recipe-add-a-netmsg
title: How to add a network message (the complete checklist)
kind: recipe
area: ui-ux
topics: [multiplayer, netcode, protocol, netguard, recipe]
sources: [src/engine/netproto.h, src/engine/netproto.cpp:ParseAny, src/engine/netproto.cpp:NetMsgName, src/space/netguard.cpp:LimitOf, src/space/netguard.cpp:NetGuard_Admit, src/space/netguard.h, src/space/netclient.cpp:OnMessage, src/space/hostserver.cpp, tools/ci/static_checks.sh, "docs/notes/incidents.md 2026-11-28 #2047", "#2649"]
paths: [src/engine/netproto.h, src/engine/netproto.cpp, src/space/netguard.cpp, src/space/netguard.h, src/space/hostserver.cpp, src/space/netclient.cpp, tools/ci/protocol_reservations.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zz
status: reviewed
---
A new kind value inside `MsgSpellFx` or `MsgFluidAction` is not a new message: their comments in `netproto.h` say the receiver ignores unknown kinds, so it needs no protocol number.

incidents.md (2026-11-28) lists only NetMsgName, the reader and LimitOf. The code needs all of this, in one change:

1. **Number.** Reserve the next `kNetProtocol` in `tools/ci/protocol_reservations.txt`, bump it in `src/engine/netproto.h` and add a line to its history comment (`ui-ux.invariant-protocol-bump-reservation`).
2. **Id.** A new enumerator in `enum class NetMsg`, before `Count`, with the next explicit number (read the last enumerator's number from `enum class NetMsg` in `src/engine/netproto.h`; do not trust a hand-written list) and its direction in the comment.
3. **Layout.** `struct MsgX`, `NetWrite(NetWriter&, const MsgX&)`, `NetRead(NetReader&, MsgX&)`. Every range check lives in `NetRead`; bounds are `k*` constants in `netproto.h`. Positions body-local with a body `NetId`. Check an offset/total pair in subtraction form (`offset <= total`, then `size > total - offset`; the sum can wrap) and cap the total (`NetRead(MsgFluidState)`).
4. **Name.** A case in `netproto.cpp:NetMsgName`.
5. **Parser.** A case in `netproto.cpp:ParseAny` (its default returns false). `NetWellFormed` runs it; without the case the host's guard calls every such message "malformed message".
6. **Guard, if a client sends it.** A case in `netguard.cpp:LimitOf` with {tokens a second, burst}. No case means {0, 0}: refused as "a message kind clients don't send".
7. **Guard capacity.** `static_assert((int)NetMsg::Count <= kGuardKinds - 8)` in `netguard.h` (`kGuardKinds` and the assert both live in `src/space/netguard.h`). Before designing a wire slice that adds N ids, compute `(int)NetMsg::Count + N` against `kGuardKinds - 8`, reading both values from those files; if it does not fit, growing `kGuardKinds` in `netguard.h` is part of the change, so list that file up front.
8. **Pinned ids.** Unit test `NetGuardCast.TheTableHoldsEveryKind` (`src/space/netguard.cpp`) holds `EXPECT_LE((int)NetMsg::Count, kGuardKinds - 8)` plus an `EXPECT_EQ((int)NetMsg::<name>, <number>)` per message group added (SkillSlot and GearBench are the current ones): extend it with the new ids' pins.
9. **Handlers.** Host: the message switch in `hostserver.cpp` (after `NetGuard_Admit`). Client: `netclient.cpp:OnMessage`. Fill the `NetClient` mirror always; code that changes the local world goes behind `gNetRole == NetRole::Client` (`ui-ux.gotcha-inprocess-clients`).
10. **Tests.** Extend `NetProto_Test` (round trip) and `NetProto.TheLargestValueEachSenderWritesReadsBack`; add or extend a `net/<name>` scenario with a joined client. Offline tests cannot catch a missing step.

**Symptoms of a missed step:** the feature works offline and for the host but a joined client's request does nothing; the host logs `host: dropped a <name> from session N (B bytes): <why>` (only the first 20 drops are logged). It happened twice: `MapPin` and `ResearchQueue` (#2047: `net/team-store` failed 5 of 26 checks), `SetGem` (#2649).

Static check 1 only warns when `NetMsg` changes without a bump; check 6 fails an unreserved number. A protocol change is a manual edit, not a code_worker job (`protocol-save` exception, docs/notes/code-worker.md): the reviewer reserves the number in `tools/ci/protocol_reservations.txt` and bumps `kNetProtocol`.
