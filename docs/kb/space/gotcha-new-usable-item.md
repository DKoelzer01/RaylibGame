---
id: space.gotcha-new-usable-item
title: "A new right-click item needs Survival_IsUsable, and a host UseItem branch if it grants to a team"
kind: gotcha
area: space
topics: [items, multiplayer, teams]
sources: ["src/space/survival.cpp:Survival_IsUsable", "src/space/survival.cpp:Survival_UseItemFor", "src/space/hostserver.cpp"]
paths: [src/space/survival.cpp, src/space/hostserver.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-triage-set6
status: draft
---
Right-click reaches `Survival_UseItem` only if `Survival_IsFood(id) || Survival_IsUsable(id)` (main.cpp); an item missing
from `Survival_IsUsable` has a dead use branch. A joined client sends the use to the server (except `repair_kit`).
`Survival_UseItemFor(..., local=false)` gets no session or team: an effect on magic state or the team (pages, potions,
research notes) needs its own branch in hostserver.cpp's `case NetMsg::UseItem`, which has `TeamOfSession`. Otherwise the
remote player's use is refused or the grant is lost. Guard UI, sounds and quests with `local`.
