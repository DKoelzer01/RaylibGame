---
id: ui-ux.gotcha-netread-range-stale
title: NetRead range checks left at an older maximum drop valid messages
kind: gotcha
area: ui-ux
topics: [multiplayer, netcode, protocol]
sources: ["#1365", "src/engine/netproto.cpp:NetRead", src/engine/netproto.h]
paths: [src/engine/netproto.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
**Symptom (#1365, closed):** a joined player's till was accepted by the server (XP given, edit applied and broadcast) but no client applied it; the spot stayed Grass. Separately the server dropped campfire light.

**Cause:** `NetRead(MsgTerrainEdit)` rejected any flag outside `0x0F`; the till flag is 16 (added with protocol 34, #1085) and the range check was never widened. A failed `NetRead` is silent on the client.

**Fix:** the check is now `m.flags & ~0x1F` in `netproto.cpp:NetRead(MsgTerrainEdit)`, with a round-trip unit test of the new value.

**Do:** when you add an enum value, flag bit, part type, item kind or a larger count that travels in a message, find that message's `NetRead` in `src/engine/netproto.cpp` and its `kMax*`/`k*Max` bounds in `netproto.h`, widen them, and extend `NetProto.TheLargestValueEachSenderWritesReadsBack`. Offline tests cannot catch this.
