---
id: progression.switch-magic
title: RAYLIBGAME_MAGIC (all magic, on by default; =0 turns off)
kind: switch
area: progression
topics: [magic, env]
sources: [src/space/magic.cpp:Magic_Enabled, src/space/alchemy.h:Alchemy_Install, src/space/magicmachines.h, "#1001"]
paths: [src/space/magic.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c Progression
status: reviewed
---
`RAYLIBGAME_MAGIC`, read with `EnvFlagOr(..., true)` in `Magic_Enabled` (`src/space/magic.cpp`): "0", "false", "off" are off; unset or empty is on.
- **Default: on** (#3792, user ruling 2026-12-11; supersedes the Q5 playtest condition): siphons steer, `Alchemy_Install` runs, tome gating applies, the magic items (`magic_items.txt`) load (`src/space/main.cpp`).
- **Off (`RAYLIBGAME_MAGIC=0`):** none of that; `magic/` scenarios need magic on (they set `RAYLIBGAME_MAGIC=1` in `s.env`, still valid).

The magic part types (`ManaSiphon`, `Distillery`, `ManaMixer`, `TransmutationCircle`...) exist in `PartType` and
`IsMachine` whether or not the flag is set; the flag gates behaviour, not the enum, so the protocol is the same
both ways. A world saved with magic on holds items that do not exist with it off (what load does then: unverified).

Other flags (UI/UX's, all need this one): `RAYLIBGAME_MANA_DEBUG` (ley line overlay, `EnvFlag`), capture helpers
`RAYLIBGAME_MAGIC_SHOW_TOME` and `_AT_NODE` (`EnvFlag`), `_ALL`, `_SIGHT`, `_WISP` (`EnvFlag`), `_CAST`, `_SPELL`,
`_BURDEN`, `_SIGHT_TIER` (raw `getenv`, a value).
