---
id: ui-ux.contract-glyph-ritual
title: "Glyph to ritual: GlyphReading, BindRitual and Ritual_StartFromGlyph"
kind: contract
area: ui-ux
areas: [ui-ux]
topics: [magic, glyphs, rituals, tests]
sources: ["src/space/glyphs.h", "src/space/glyphritual.cpp:BindRitual", "src/space/glyphritual.cpp:Ritual_StartFromGlyph", "src/space/ritual.cpp:Ritual_StartLocal", "#3793"]
paths: [src/space/glyphs.h, src/space/glyphs.cpp, src/space/glyphritual.h, src/space/glyphritual.cpp, src/space/ritual.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`ReadGlyph(strokes, tier)` (over `AnalyzeSeal`, ui-ux.subsystem-seal-recogniser-api) gives sigil (aspect id), verb,
modifiers in ring order, dots and `precision`. `Glyphs_Unlocked` lists sigils with `kGlyphSigilPoints` aspect points,
plus all verbs and modifiers from tier 1.
`BindRitual` is pure: effect = verb, strain from the ring count, cut by `GlyphPrecisionBonus(precision)` (none at 0.5).
It applies the full cut; the 25% cap named in glyphs.h is not in this path.
`Ritual_StartFromGlyph` picks the `Ritual_All()` entry with `aspect == sigil && verb == effect` (rituals.txt), adds the
glyph strain, then calls `Ritual_StartLocal`, which adds the ritual's own strain; a refusal other than backlash
restores the magic state. Refused without `Net_IsAuthority()`.
Tests: `Ritual_StartLocal` needs magic on (the default) and a team (`Teams_Reset`, `Teams_CreateSolo`); with no team it
refuses "not learned yet".
