---
id: core.gotcha-spellhost-tables
title: SpellHost_EnsureTables lazily loads mana, tokens and foci - not the tome
kind: gotcha
area: core
topics: [spells, test-rigs, tables]
sources: ["src/space/spellhost.cpp:SpellHost_EnsureTables", "src/space/spellhost.h:SpellHost_ApplyEdit", "#471"]
paths: [src/space/spellhost.cpp, src/space/spellhost.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
`SpellHost_EnsureTables` (spellhost.cpp) loads Mana_Load, SpellTokens_Load and Foci_Load - it does not load the Tome. Nothing in the game loads the spell tables at start (spellhost.h comment: only the tests did); team tome state comes from the caller, e.g. `SpellHost_ApplyEdit` takes a `TomeState` parameter.

`SpellHost_ApplyEdit` calls EnsureTables itself and refuses with "spells are not available" when a table would not load (so does the cast-request path, which answers NoFocus). The tables load on first use, so a test needs no explicit call, but a test that reads the tables directly (Foci_Types, SpellTokens_All) before any SpellHost call sees them empty.

Do not assume the tome is loaded: pass the TomeState.
