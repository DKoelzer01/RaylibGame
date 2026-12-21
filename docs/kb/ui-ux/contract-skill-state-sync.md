---
id: ui-ux.contract-skill-state-sync
title: Skill sync: MsgSkillState carries the full save text, the client loads four tokens
kind: contract
area: ui-ux
topics: [multiplayer, skills, gamesave]
sources: ["src/space/gamesave.cpp:Skills_LoadLine", "src/space/hostserver.cpp", "#333"]
paths: [src/space/gamesave.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
The host sends each player's skill state as MsgSkillState carrying the full `Skills_SaveText` (hostserver.cpp). The client stores it through the same token gate as a save file: gamesave.cpp routes a line to `Skills_LoadLine` only when its token is `skill_xp`, `perk`, `keystone_slot` or `ability_bind` - the check appears twice in gamesave.cpp, once for the remote player's line list and once for the local one. Any other token is silently dropped.

Why: one parser for save files and network state keeps both in sync; ability_bind reached both lists with #3433. Do not add a skill token without adding it to both lists in gamesave.cpp.
