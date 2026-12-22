---
id: ui-ux.ritual-system
title: "Rituals: the table, the start gates and the daily record"
kind: subsystem
area: ui-ux
topics: [magic, rituals]
sources: ["src/space/ritual.h", "src/space/ritual.cpp:Ritual_StartLocal", "resources/data/rituals.txt", "src/space/potions.h:Potion_Day", "#1259"]
paths: [src/space/ritual.h, src/space/ritual.cpp, src/space/potions.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
Rituals live in src/space/ritual.h and src/space/ritual.cpp; the table and its tuning values are in `resources/data/rituals.txt`. A `RitualDef` names an aspect, verb, effect (`RitualEffect::CureBurden` or `Weather`), reagents, strain, a daily flag and its sites (circle, shrine).

**Start** (`Ritual_Perform`), in order: magic on; the ritual is known; `Ritual_CheckStart` (learned: a team tome page, or no page lists it; site; once a day for daily ones; reagents). Then strain: a backlash consumes nothing. Then burden toll, reagents, effect (`Burden_Cure` or `Weather_CallRitual`), daily record.

**Who calls it:** `Ritual_StartLocal` for the local player (it refuses without `Net_IsAuthority()`); a joined client's window sends `MsgRitualRequest` (`NetClient_Ritual`) and `hostserver.cpp:Host_Ritual` runs it on the server's copy of the player.

**Where the player meets it:** `Ritual_Update` opens the window on the ritual key within `kRitualRange` of a circle or shrine part. Glyphs start rituals too (`ui-ux.contract-glyph-ritual`).

**In-game day:** other code asks `Ritual_GameDay()` or `Potion_Day()` / `Potion_DayOn(body)` (src/space/potions.h). Use one of these rather than copying the day formula; copies exist in ritual.cpp and ptobserve.cpp.
