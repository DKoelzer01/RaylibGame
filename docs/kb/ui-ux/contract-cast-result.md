---
id: ui-ux.contract-cast-result
title: "MsgCastResult on the wire: who fills pos/steps"
kind: contract
area: ui-ux
topics: ["multiplayer", "spells", "netproto"]
sources: ["src/engine/netproto.h:MsgCastResult", "src/space/hostserver.cpp:SendCastResults", "src/space/netclient.cpp:NetClient_Cast", "src/space/magicsight.cpp:ClientDeck_Feed"]
paths: ["src/engine/netproto.h", "src/space/hostserver.cpp", "src/space/netclient.cpp", "src/space/spellcastcore.cpp", "src/space/spelleditor.cpp", "src/space/magicsight.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 UI/UX
status: draft
---

**MsgCastResult** (netproto.h) carries seq, outcome, reason, spentTenths, refundTenths, pos, steps, waitMs, flags. Every field defaults to 0: a sender that skips one puts 0 on the wire.

**Who fills pos/steps:**
- `OnCastRequest` (hostserver.cpp) clamps the caster's `FocusDeck::pos` into m.pos for both WindupStarted and Refused; steps stays 0 there.
- `SendCastResults` (hostserver.cpp) fills m.pos/m.steps from the cast event (clamped to a byte). step and steps come from `SpellCastCore::Step` (spellcastcore.cpp): step is the deck pos when the step fired (before Deck_Finish advances it), steps is the plan's step count.
- Refunds are the exception: they reuse the original request's seq (the host's castOwner map) with outcome Refunded and leave pos/steps at 0 — a refund always reads pos=0, steps=0, not "step 0 of a real deck".

**Client side:**
- `NetClient_Cast` (netclient.cpp/netclient.h) returns 0 when the cast cannot be sent (not Joined, no connection, slot outside kFocusSlots, or CastGate_MaySend false), otherwise the request's seq. To attribute a result, match MsgCastResult.seq against that return value.
- Results land in `NetClient::castResults` (netclient.h), a deque bounded in place (the NetMsg::CastResult case in netclient.cpp pops the oldest past its cap), plus `lastCastResult`, the newest.

**Deck reconstruction:** a client that mirrors the deck must replicate `Deck_Finish` (spelldeck.h): noMana leaves pos unchanged with a retry delay; a cast or a fizzle does ++pos and waits the delay; past the last step it wraps to 0 and waits the longer of delay and recharge.

The client's mirror is `ClientDeck` in src/space/magicsight.cpp: `ClientCastUpdate` records seq, slot, book and item when a request is sent, `ClientDeck_Feed` takes each matching result (`WindupStarted` sets pos; `Cast`/`Fizzle` advance it; other outcomes leave it), `HeldSpellLine` shows it when the role is Client, and it resets when the client connection is gone. Test: `MagicSightCast.ClientDeckMirrorTracksTheHostDeck`.

**HUD safety:** `SpellEditor_HudLine` (spelleditor.cpp) clamps an out-of-range deck position to 0, so a refund's pos=0/steps=0 cannot index past a plan.
