---
id: ui-ux.test-map-spells
title: Tests that guard spells and magic state
kind: test-map
area: ui-ux
topics: [magic, spells, testing, scenarios]
sources: [tests/scenarios/magic_spell_join.cpp, tests/scenarios/magic_spell_players.h, tests/scenarios/ui_spell_editor.cpp, src/space/spellrun_tests.cpp, src/space/spellcompile.cpp, src/space/spellhost.cpp, src/space/spelldeck.cpp, tools/ci/scenario_owners.txt]
paths: [tests/scenarios, src/space/spellrun_tests.cpp, src/space/spellcompile.cpp, src/space/spellhost.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Unit tests (hosted CI; counts on b5be3c6c):** `spellrun_tests.cpp` 50, `spellcompile.cpp` 40, `spellhost.cpp` 31, `spellcarriers.cpp` 16, `spelltokens.cpp` 15, `spellcast.cpp` 14, `spelleditor.cpp` 13 (`SpellEditor.*`), `spellgraph.cpp` 12 (`SpellGraph.StarterTextIsExact`, `TextIsCanonicalAndIdempotent`, `RejectsUnknownVersion`, `RejectsTooLongBeforeAnythingElse`...), `focusbooks.cpp` 9, `spelldeck.cpp` 6 (`SpellDeck.RefusalOrder`, `WindupFloorsToTicks`, `DeckAdvancesAndRecharges`, `SlotSwitchResetsPositionNotReadyTick`, `NoManaDoesNotAdvance`, `StaggerInterruptsAndSpendsNothing`), `spellfx.cpp` 6, `spellplans.cpp` 5, `spelleffects.cpp` 5, `spellcastcore.cpp` 4 (`SpellCastCore.*`), `foci.cpp` 2, `tome.cpp` 13, `burdensymptoms.cpp` 11, `magicsight.cpp` 7, `shrine.cpp` 7, `burden.cpp` 6, `mana.cpp` 6.

**Scenarios** (env `RAYLIBGAME_MAGIC=1`, most also `RAYLIBGAME_MAGIC_ALL=1`; without `_ALL`, so tome pages gate: `magic/spell-cast`, `spell-join-gated`, `focus-inscribe`, `tome-join`, `tome-gate`, `shrine`, `burden-shade`; `magic/mana-conjure` sets no magic env; `magic/spell-*` carry tags `magic, factory` so they run in runner part 1, except `magic/spell-bench` with `magic, perf`; `magic/focus-inscribe` and `magic/tome-join` carry `multiplayer, net`; `magic/mana-conjure` `world, terrain, magic`; `magic/burden-shade` `magic, creatures, visual`, GPU runner only):
- What each asserts: `ui-ux.test-map-magic-scenarios`.
- `magic/spell-cast` (the key and right click cast; "an interactable still opens" is NOT tested by any scenario), `magic/spell-deck`, `magic/spell-refund`, `magic/spell-burst`, `magic/spell-pulse`, `magic/spell-bolt`, `magic/spell-bolt-wall`, `magic/spell-bolt-bench`, `magic/spell-bench` (perf).
- Joined: `magic/spell-join` (wind-up 350 ms, 12.0 mana spent, guard admits at most 12 of 30 requests, slot 6 never parses), `magic/spell-join-gated` (tome page gates; refused edit; survives save, load, rejoin), `magic/spell-bolt-join`, `magic/spell-heal-other`, `magic/spell-pvp` (args `--pvp`), `magic/focus-inscribe` (#2595), `magic/tome-join` (#2592), `net/magic-state` (#2400).
- State: `magic/tome-gate`, `magic/mana-conjure` (file `magic_conjure.cpp`), `magic/shrine`, `magic/burden-shade`.
- UI and looks: `ui/spell-editor`; `visual/spell-icons`, `visual/spell-windup`, `visual/spellfx-table`, `visual/spellfx`, `visual/ward-dome`, `visual/mana-field`; `combat/spell-bolt`; `perf/mana-field`.

The two-player rig `tests/scenarios/magic_spell_players.h` (#2820) is used by `magic/spell-heal-other` and `magic/spell-pvp` only; the other joins have their own helpers. `magic/shrine` carries tags `magic, shrine, build, factory`, `magic/tome-gate` `magic, alchemy, machines, factory`.

**Flaky on the runner (issue #2832, open):** `magic/focus-inscribe` (wand count checks), `magic/mana-conjure`, `magic/spell-join-gated`; cause unconfirmed. `magic/*` failures route to Progression by `scenario_owners.txt`.
