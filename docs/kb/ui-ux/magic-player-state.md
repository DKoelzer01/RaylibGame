---
id: ui-ux.magic-player-state
title: Per-player magic state - pool, magic sight, strain and burden, the shrine
kind: subsystem
area: ui-ux
topics: [magic, player, saves]
sources: [src/space/magicsight.h, src/space/burden.h, src/space/shrine.h, src/space/tome.h, src/space/playersession.h, src/space/ritual.h, src/space/ritual.cpp, "#1249", "#1255", "#2402", "#1251", "#1259"]
paths: [src/space/magicsight.h, src/space/burden.h, src/space/shrine.h, src/space/tome.h, src/space/ritual.h, src/space/ritual.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
`struct MagicPlayerState` (`src/space/magicsight.h`) is the `magic` member of each `PlayerSession`: `sight`, `shown`, `sightTier` (0/1/2 = 50/150/400 m), `throughRock`, `found`, `aspects` (per player), `strain` and `burden` (0-100 each; dying clears neither), `wardingCharm`, `pool = 100`, `poolMax = 100`, `studied` (type -> times). It is saved in the player record (`MagicSight_SaveText`, `MagicSight_LoadLine`: lines `magic_sight`, `magic_pool`, `magic_studied`).

**Magic sight (#1249):** a permanent buff; `Act::MagicSight` (Y) toggles the overlay with a tap shorter than `kSightTapSeconds = 0.3` s, holding it for `kStudySeconds = 3.0` s studies a node, creature or rock. While shown it reserves `kSightReserve = 0.10` of the pool. `MagicSight_Available(s)` is the pool free for spells; `MagicSight_ShownPool(pool, pendingSpentTenths)` is what a joined client's HUD draws. The pool regenerates faster on ley lines (`MagicSight_Regen`).

**Strain and burden (#1255, `burden.h`):** strain is short-term and drains over minutes (3x asleep); at the top a backlash that never kills (`Burden_BacklashHealth`: never below a quarter). Burden lasts: `BurdenBand { Clear, Unsettled, Marked, Frayed, Overburdened }` (0-19 Clear ... 80-100 Overburdened) with `Burden_RegenFactor` (-10% from Unsettled), `Burden_CostFactor` (+10% from Marked), `Burden_MisfireChance` (spells of 5+ parts from Frayed), `Burden_BacklashAt` (100; Overburdened 85). Symptoms never touch builds, machines, items or other players, never kill, and pause while loading, paused, in a menu, asleep, in a fight or inside a shrine's ward.

**Shrine (#2402, `shrine.h`):** a placeable ward: `kShrineWard = 16` m, a night mostly spent inside removes `kShrineNightCure = 10` burden (GUESS), a night needs `kShrineMinNight = 30` s of darkness. `Shrine_InWard`, `ShrineNight_Step`. Scenario `magic/shrine`.

**Tome (#1251, `tome.h`):** pages (`resources/data/tome.txt`) cost aspects and are kept per TEAM; aspects are per player. A page's `unlocks` may hold `spell:<token id>`; this gates the editor and the server's edit check. Protocol: `TomeUnlock` (client), `TomePages` (server; `kMaxTomePages = 128`).

**Rituals (#1259, `src/space/ritual.h`):** `Ritual_LoadText` parses `resources/data/rituals.txt` (purification, weather calling). `Ritual_StartLocal` checks the site, daily limit and reagents in the player inventory, adds strain (a backlash consumes nothing) and a 2.0 burden toll (GUESS), then `Burden_Cure` or `Weather_CallRitual`, records the day, counts `QuestBook_Count("arcane_ritual")` and toasts. `Ritual_Unlocked` follows the team's `circle_rituals` tome page. `Ritual_Update`, called from `MagicSight_Update`, opens the window near a TransmutationCircle or Shrine part within `kRitualRange` = 4 m (GUESS) on the semicolon key (GUESS; R is Act::Rotate). Scenario `magic/ritual`.

Everything here is behind `RAYLIBGAME_MAGIC`.
