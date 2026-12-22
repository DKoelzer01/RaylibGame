---
id: space.gotcha-use-item-no-position
title: "Survival_UseItemFor knows the item, not who or where the player is"
kind: gotcha
area: space
topics: [multiplayer, items]
sources: ["src/space/survival.cpp:Survival_UseItemFor", "src/space/hostserver.cpp"]
paths: [src/space/survival.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
A client's use request (`MsgUseItem`) carries only the item id. For items its UseItem case does not handle itself, the host calls `Survival_UseItemFor(id, survival, inventory, stats,
local=false)` with the remote's state, but no session or position, and the global `player` there is the host's. A gadget
effect that needs the user's position must not read `player` inside it: handle it in the host's UseItem case
(hostserver.cpp), which has the session, or pass the position in.
