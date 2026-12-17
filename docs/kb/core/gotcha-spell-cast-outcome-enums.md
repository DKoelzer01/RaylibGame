---
id: core.gotcha-spell-cast-outcome-enums
title: Four spell enums that look parallel but are not: outcome numbers differ per enum
kind: gotcha
area: core
topics: [spells, enums, netproto]
sources: ["src/space/spellcastcore.h:SpellCastOutcome", "src/engine/netproto.h:NetCastOutcome", "src/space/spelldeck.h:DeckReason", "src/space/spellcompile.h", "#464", "#472"]
paths: [src/space/spellcastcore.h, src/engine/netproto.h, src/space/spelldeck.h, src/space/spellcompile.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
The spell code has four enums that read like one family but are not interchangeable. `SpellCastOutcome` (spellcastcore.h): Cast, Fizzled, NoMana, Interrupted, NoFocus - no explicit numbers. `NetCastOutcome` (netproto.h): WindupStarted = 0, Cast = 1, Fizzled = 2, NoMana = 3, Refused = 4, Interrupted = 5, Refunded = 6, Count. Its reason field renumbers per kind: Refused carries a `DeckReason` (spelldeck.h: None = 0, Dead = 1, NoFocus = 2, EmptySlot = 3, Busy = 4, Invalid = 5); Refunded carries kNetRefundMiss = 1, kNetRefundEnded = 2, kNetRefundBranch = 3. Compile-error reasons (spellcompile.h) include DanglingModifier, EmptyMulti, EmptyBranch, EchoOutside, NoEffect, TooManyEffects, InverseOnCarrier, NoTarget. Backlash kinds: kNetCastBacklash = 1, kNetCastBurden = 2.

The same number means different things per enum (2 is Fizzled in NetCastOutcome but Invalid in DeckReason). Do not cast between these enums or compare their numbers; translate at the boundary.
