---
id: progression.switch-magic
title: RAYLIBGAME_MAGIC (all magic, off by default)
kind: switch
area: progression
topics: [magic, env]
sources: [src/space/magic.cpp:Magic_Enabled, src/space/alchemy.h:Alchemy_Install, src/space/magicmachines.h, "#1001"]
paths: [src/space/magic.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
`RAYLIBGAME_MAGIC`, read with `EnvFlag()` in `Magic_Enabled` (`src/space/magic.cpp`): unset, "", "0", "false", "off"
are off.
- **Default: off.** No siphons steered, no alchemy (`Alchemy_Install` runs only with it), no tome gating, and the
  magic items (`magic_items.txt`) are not loaded (`src/space/main.cpp`).
- **On:** needed by every `magic/` scenario.

The magic part types (`ManaSiphon`, `Distillery`, `ManaMixer`, `TransmutationCircle`...) exist in `PartType` and
`IsMachine` whether or not the flag is set; the flag gates behaviour, not the enum, so the protocol is the same
both ways. A world saved with magic on holds items that do not exist with it off (what load does then: unverified).

Other flags (UI/UX's, all need this one): `RAYLIBGAME_MANA_DEBUG` (ley line overlay, `EnvFlag`), capture helpers
`RAYLIBGAME_MAGIC_SHOW_TOME` and `_AT_NODE` (`EnvFlag`), `_ALL`, `_SIGHT`, `_WISP` (`EnvFlag`), `_CAST`, `_SPELL`,
`_BURDEN`, `_SIGHT_TIER` (raw `getenv`, a value).
