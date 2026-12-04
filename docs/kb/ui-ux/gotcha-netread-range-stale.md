---
id: ui-ux.gotcha-netread-range-stale
title: NetRead range checks left at an older maximum drop valid messages
kind: gotcha
area: ui-ux
topics: [multiplayer, netcode, protocol]
sources: ["#1365", "#3010", "src/engine/netproto.cpp:NetRead", src/engine/netproto.h, "src/space/hostserver.cpp:Host_BroadcastTerrainEdit"]
paths: [src/engine/netproto.cpp, src/engine/netproto.h, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Symptom (#1365, closed):** a joined player's till was accepted by the server (XP given, edit applied and broadcast) but no client applied it; the spot stayed Grass. Separately the server dropped campfire light.

**Cause:** `NetRead(MsgTerrainEdit)` rejected any flag outside `0x0F`; the till flag is 16 (added with protocol 34, #1085) and the range check was never widened. A failed `NetRead` is silent on the client.

**Fix:** the check is now `m.flags & ~0x1F` in `netproto.cpp:NetRead(MsgTerrainEdit)`, with a round-trip unit test of the new value.

**It happened again, open on staging: #3010** (clients refuse the host's unfill terrain edit, flag 32). `hostserver.cpp:Host_BroadcastTerrainEdit` (#2789) writes `e.unfill ? 32 : 0` and `netclient.cpp` would apply it, but the mask is still `~0x1F`, so every client drops the message: a conjured field's fill never clears on clients. `NetProto.TheLargestValueEachSenderWritesReadsBack` even asserts that flag 32 is refused ("a flag nobody sends"): a pinned "refused" value in that test is a claim about every sender, so re-check it when you add a sender. Until #3010 is fixed, do not copy the `~0x1F` mask as correct.

**Do:** when you add an enum value, flag bit, part type, item kind or a larger count that travels in a message, find that message's `NetRead` in `src/engine/netproto.cpp` and its `kMax*`/`k*Max` bounds in `netproto.h`, widen them, and extend `NetProto.TheLargestValueEachSenderWritesReadsBack`. Offline tests cannot catch this.
