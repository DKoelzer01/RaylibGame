---
id: ui-ux.state
title: Where UI/UX and Adventure stands (2026-12-22)
kind: state
area: ui-ux
topics: [state, magic, spells, multiplayer, ui, audio]
sources: ["issue index read 2026-12-04 18:13 UTC (#2578, #2917-#2923, #2832, #1972, #2119, #2423, #1724, #998, #2279, #1729, #2955, #1626, #1421, #2720, #2824)", src/engine/netproto.h:kNetProtocol, src/space/menus.h:GameSettings, src/space/spelleditor.h, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
paths: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, src/engine/netproto.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 775aa36e kb-uiux-3893
status: reviewed
---
From the issue index and staging code, not a handoff. Issues stay open until develop; "fixed" below = label `fixed in open PR` (a completing PR is merged into staging) or closed.

**Main work: the spell grammar**, #2578 (Magic: Noita-style spell grammar, gated by focus tier), open. On staging: phase 1 (tokens, graph, compiler, interpreter, focus books, cast host, wire messages, editor) and the phase 2-3 tokens (bolt, burst, orb, pulse, split, bounce, seek, chain...). `kNetProtocol` is 153. Phase 4:
- #2917 (Spell phase 4: editor polish): open; undo, box select, zoom and arrow-key navigation are on staging.
- #2923 (Spell phase 4: hold-to-cast toggle): fixed; `GameSettings::holdToCast`, the "Hold to cast" row and `MagicSight_CastPress` are on staging.
- #2921 (Spell phase 4: starter wand quest): fixed; `resources/data/quests.txt` has the quest (task `spell_cast 1`).
- #2918 (Spell phase 4: dry-run dummy and aim preview): the aim preview is on staging (`SpellWorld_AimCtx`, `SpellFx_AimDots`, scenario `magic/aim-preview`, `ui-ux.test-map-aim-preview`); whether the dry-run dummy half landed was not checked.
- #2919 (Spell phase 4: scroll item), #2920 (Spell phase 4: personal spell library and team spellbook; needs messages and a save block): open. #2922 (Spell phase 4: focus-book sweep for destroyed items): closed.
- Looks: #2782 (Spell UI look 4: projectile, impact and cast-hand looks by element), open.
- Rituals exist (src/space/ritual.cpp, `ui-ux.ritual-system`); a joined client's ritual goes to the host (`MsgRitualRequest`).

**Multiplayer:** #3010 (Clients refuse the host's unfill terrain edit, flag 32): fixed on staging. #2824 (Dedicated server: WorldFingerprint holds the main thread 28-46 s in every join), open; staging warms the fingerprint ahead of the join (`WorldFingerprint_Warm`). #998 (the host ships the terrain bake to joining clients), fixed: `BakeWant`, `NetClient_FetchBake` and the host's handler are on staging.

**UI and audio:** #2279 (Cancel a new world's first erosion bake), open; #1729 (Frame cap applies only after leaving the settings menu), fixed, needs playtest; #2955 (Settings Gameplay tab: the 11th row runs past the Back button), open without the `fixed in open PR` label, though the fix (`SettingsRowHeight`) and its unit test are on staging; #1626 (Recording indicator keeps flashing), needs playtest; #1724 (Audio v2: positional sounds always seem to come from the west), fixed. Audio v2 is on by default (`RAYLIBGAME_AUDIO_V2=0` for the old engine).

**Red or flaky tests:** see `tools/ci/known_failures.txt` and `tools/ci/nightly_scenarios.txt`, which carry owner, issue and date.
