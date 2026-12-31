---
id: lighting.item-use
title: "Item use: Survival_UseItem, the server UseItem case, and what RMB does in hand"
kind: subsystem
area: lighting
topics: [items, hotbar, multiplayer]
sources: [src/space/survival.cpp:Survival_UseItem, src/space/survival.cpp:Survival_UseItemFor, src/space/hostserver.cpp, src/space/hotbar.cpp, src/space/combat.cpp:RmbUsedByHand, "#337"]
paths: [src/space/survival.cpp, src/space/hotbar.cpp, src/space/hostserver.cpp, src/space/combat.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Use:** the client calls `Survival_UseItem(id)` (src/space/survival.cpp). Joined to a server it sends a use request (except `repair_kit`); else it runs `Survival_UseItemFor` on the local state.

**Server:** the `NetMsg::UseItem` case (src/space/hostserver.cpp) handles potions, the First Sight page and research notes itself, then `Survival_UseItemFor` on the session's inventory and vitals. A new usable item that must work for joined players must work in `Survival_UseItemFor` with `local == false`, or get its own branch in this case (as potions, the page and notes do).

**Hotbar (src/space/hotbar.cpp):** food is eaten by holding RMB; lights (`Hotbar_IsLight`: torches) and placeables (`Hotbar_IsPlaceable`: snare, hotbar.h) are held and set down with RMB; other usable items are used at once when selected.

**RMB priority:** `RmbUsedByHand` (src/space/combat.cpp) lists what keeps RMB for the main hand, so an off-hand shield does not block: a focus (magic on), a held filler or bucket or food, lights, placeables, `Ranged_RmbAims` items, hoes. A new RMB item goes there too.
