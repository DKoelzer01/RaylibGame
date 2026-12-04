---
id: ui-ux.filemap-spells
title: Which spell and magic file holds what
kind: filemap
area: ui-ux
topics: [magic, spells, filemap]
sources: [src/space/spelltokens.h, src/space/spellgraph.h, src/space/spellcompile.h, src/space/spellrun.h, src/space/spellhost.h, src/space/spellcastcore.h, src/space/spellworld.h, src/space/spellfx.h, tools/ci/scenario_map.txt]
paths: [src/space/spellhost.h, src/space/spellworld.h, tools/ci/scenario_map.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
All in `src/space` unless noted. Pure = no world, no ImGui, unit tested at the end of its .cpp.

**Grammar (pure):** `spelltokens` (the token table), `spellgraph` (text <-> graph), `spellcompile` (graph -> plan, 40 unit tests), `spellrun` (interpreter; tests in `spellrun_tests.cpp`, 50), `spelldeck` (deck and refusals), `spellcast` (paying a step, refunds), `spellcastcore` (requests, wind-up, fire; driven with fakes in tests), `spellplans` (the plan cache), `spelleffects` (effect hooks by key).

**World binding:** `spellhost` (the cast host: `SpellHost_Request`, `SpellHost_Step`, `SpellHost_ApplyEdit`; 31 unit tests), `spellworld` (who the casters are, what a spell does to the world, `SpellWorld_SendFx`, pvp rules), `spellcarriers` (bolts on the projectile core, bursts).

**Client and UI:** `spellfx` (particles and lights of a cast; `resources/data/spellfx.txt`), `spelleditor` (editor model), `spelltab` (editor view), `spellstyle.h` (colours, sizes), `spellicons` (`resources/data/spellicons.txt`), `magicsight` (sight overlay, pool, cast key and slot, HUD plate).

**State and items:** `foci` (`resources/data/foci.txt`), `focusbooks`, `mana` (`resources/data/mana.txt`), `manafield`, `burden`, `burdensymptoms`, `shrine`, `wardfx`, `tome` and `tometab` (`resources/data/tome.txt`, `aspects.txt`), `magic` (`Magic_Enabled`), `magicdiscovery`.

**Progression's side of magic** (not this area): `magicmachines`, `potions`, `transmute`, `alchemy`, `resources/data/magic_items.txt`.

**Engine:** `src/engine/conjurefield`, `src/engine/translucent`. **Wire:** `src/engine/netproto.h` (TomeUnlock, TomePages, FocusEdit, FocusSlot, CastRequest, CastResult, SpellFx).

**Tests:** `tests/scenarios/magic_*.cpp` with the rig header `tests/scenarios/magic_spell_players.h` (#2820), `ui/spell-editor`, `net/magic-state`, `visual/spell*`.

**Runner map** (`tools/ci/scenario_map.txt`): `spelleditor|spelltab|spellstyle|spellicons` -> `ui/spell-editor`; `magic*|mana*|potions|tome*|aspects|burden` -> `tag:craft,tag:skills`. Every other `spell*` file (`spelltokens`, `spellgraph`, `spellcompile`, `spellrun`, `spelldeck`, `spellcast`, `spellcastcore`, `spellplans`, `spelleffects`, `spellhost`, `spellworld`, `spellcarriers`, `spellfx`) and `focusbooks`, `foci`, `shrine` match no line and fall to the DEFAULT `tag:world`, which holds none of the `magic/spell-*` scenarios (tags `magic, factory`). After changing one of them, name the scenarios yourself: `gh workflow run selfhosted.yml` with the extra-scenarios input, or the sandbox.
