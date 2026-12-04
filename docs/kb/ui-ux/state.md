---
id: ui-ux.state
title: Where UI/UX and Adventure stands (2026-12-04)
kind: state
area: ui-ux
topics: [state, magic, spells, multiplayer, ui, audio]
sources: ["issue index read 2026-12-04 18:13 UTC (#2578, #2917-#2923, #2832, #1972, #2119, #2423, #1724, #998, #2279, #1729, #2955, #1626, #1421, #2720, #2824)", src/engine/netproto.h:kNetProtocol, src/space/menus.h:GameSettings, src/space/spelleditor.h, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
paths: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, src/engine/netproto.h]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
From the issue index and staging code, not a handoff. Issues stay open until develop; "fixed" below = label `fixed in open PR` (a completing PR is merged into staging).

**Main work: the spell grammar**, #2578 (Magic: Noita-style spell grammar, gated by focus tier), open. On staging: phase 1 (tokens, graph, compiler, interpreter, focus books, cast host, wire messages, editor) and the phase 2-3 tokens (bolt, burst, orb, pulse, split, bounce, seek, chain...). `kNetProtocol` is 88. Phase 4:
- #2917 (Spell phase 4: editor polish): fixed; `SpellEditor_Undo` is on staging; box select, zoom, keyboard navigation not looked for.
- #2923 (Spell phase 4: hold-to-cast toggle): fixed; `GameSettings::holdToCast` is on staging.
- #2921 (Spell phase 4: starter wand quest): fixed; code not checked.
- #2918 (Spell phase 4: dry-run dummy and aim preview): open, no label; no aim-preview setting, `SpellWorld_AimCtx` or `SpellFx_AimDots` on staging.
- #2919 (Spell phase 4: scroll item), #2920 (Spell phase 4: personal spell library and team spellbook; needs messages and a save block), #2922 (Spell phase 4: focus-book sweep for destroyed items): open, no label.
- Looks: #2782 (Spell UI look 4: projectile, impact and cast-hand looks by element), open.
- No ritual code exists on staging (plan only: `docs/plans/magic-pass-2.md`).

**Multiplayer:** #2824 (Dedicated server: WorldFingerprint holds the main thread 28-46 s in every join), open; #998 (the host ships the terrain bake to joining clients), fixed.

**UI and audio:** #2279 (Cancel a new world's first erosion bake), open; #1729 (Frame cap applies only after leaving the settings menu), fixed, needs playtest; #2955 (Settings Gameplay tab: the 11th row runs past the Back button), open, no label, though its unit test is on staging; #1626 (Recording indicator keeps flashing), needs playtest; #1724 (Audio v2: positional sounds always seem to come from the west), fixed. Audio v2 is still behind its flag.

**Red or flaky tests**
- `net/late-join-lag`: #1972 (sim-time deadlines expire before wall-clock work), fixed, yet still a known-failure line (until 2026-12-05) and quarantined to nightly (until 2026-12-12).
- `ui/map-live`: #2423 (the furnace is not machine on the close-up map, the pit depth is -3.3 m), open; known-failure line until 2026-12-06.
- The runner's join test: #1421 (clients never see the test creature) and #2720 (test_join fails on every run), both fixed, both still listed.
- #2832 (Runner: magic/focus-inscribe fails on staging while the sandbox passes): open, cause unknown.

Static check 8 fails once a known-failure line passes its date.
