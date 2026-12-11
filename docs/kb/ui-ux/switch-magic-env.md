---
id: ui-ux.switch-magic-env
title: RAYLIBGAME_MAGIC and RAYLIBGAME_MAGIC_ALL (and the other magic env switches)
kind: switch
area: ui-ux
topics: [magic, spells, env]
sources: [src/space/magic.cpp:Magic_Enabled, src/space/spellhost.cpp, src/space/spelltab.cpp, src/space/magicsight.cpp, src/space/magicsight.h, src/space/spellplans.h]
paths: [src/space/magic.cpp, src/space/spellhost.cpp, src/space/magicsight.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
`RAYLIBGAME_MAGIC` (read with `EnvFlagOr` in `magic.cpp:Magic_Enabled`): on by default (#3792, user ruling 2026-12-11); `RAYLIBGAME_MAGIC=0` (or `false`/`off`) turns it off. Off: no magic at all (no mana field, sight, tome, foci, spells, Spells and Tome tabs), magic_items.txt not loaded. All magic code must check `Magic_Enabled()`.

`RAYLIBGAME_MAGIC_ALL` (`EnvFlag`; `spellhost.cpp`, `spelltab.cpp`, `magicsight.cpp`): default off. On: every spell token is usable without tome pages (the same as creative), for tests and playtests.

Scenarios set both in `s.env` (most `magic/spell-*`); `magic/spell-cast` sets only `RAYLIBGAME_MAGIC=1`.

Others, all test or playtest aids, default unset: `RAYLIBGAME_MAGIC_SIGHT` (=1 grants magic sight, =show also shows it), `RAYLIBGAME_MAGIC_SIGHT_TIER` (0-2: 50/150/400 m), `RAYLIBGAME_MAGIC_SPELL`, `RAYLIBGAME_MAGIC_CAST` (auto-cast interval), `RAYLIBGAME_MAGIC_BURDEN`, `RAYLIBGAME_MAGIC_WISP`, `RAYLIBGAME_MAGIC_SHOW_TOME`, `RAYLIBGAME_MAGIC_AT_NODE`. Read the `getenv` call before using one; their value formats differ.

Magic left its flag: on by default since 2026-12-11 (#3792; supersedes the Q5 playtest condition in notes/decisions.md).
