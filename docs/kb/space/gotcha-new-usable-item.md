---
id: space.gotcha-new-usable-item
title: "A new usable item needs Survival_IsUsable, and a host UseItem branch if it grants to a team"
kind: gotcha
area: space
topics: [items, multiplayer, teams]
sources: ["src/space/survival.cpp:Survival_IsUsable", "src/space/survival.cpp:Survival_UseItemFor", "src/space/hotbar.cpp:Hotbar_Press", "src/space/main.cpp", "src/space/hostserver.cpp"]
paths: [src/space/survival.cpp, src/space/hostserver.cpp, src/space/main.cpp, src/space/hotbar.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
A non-food item is used by selecting its hotbar slot (`Select` in hotbar.cpp: number key or wheel) or with the off-hand use
key (main.cpp); both call `Survival_UseItem` only if `Survival_IsUsable(id)` (the off hand also takes food), so an item
missing from it has a dead use branch. A joined client sends the use to the server (except `repair_kit`).
`Survival_UseItemFor(..., local=false)` gets no session or team: an effect on magic state or the team (pages, potions,
research notes) needs its own branch in hostserver.cpp's `case NetMsg::UseItem`, which has `TeamOfSession`. Otherwise the
remote player's use is refused or the grant is lost. Guard UI, sounds and quests with `local`.
