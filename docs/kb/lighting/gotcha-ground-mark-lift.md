---
id: lighting.gotcha-ground-mark-lift
title: Ground decals need centimetres of lift (runes 15 cm, marks 6 cm), and grass hides them
kind: gotcha
area: lighting
topics: [fx, decals, magic, captures]
sources: [src/space/wardfx.cpp:DrawRunes, src/space/spellfx.cpp:PlaceMark, tests/scenarios/visual_spellfx.cpp, "handoff 2026-12-01 Lighting", "#2776", "#2808"]
paths: [src/space/spellfx.cpp, src/space/wardfx.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c lighting-verify
status: draft
---
**Symptom:** a rune, ring or scorch mark on the ground flickers, sinks into the terrain, or is missing in a capture.

**Cause:** these draws test depth without writing it, and the drawn terrain mesh differs from the sampled surface by centimetres. A rune 3 cm up was hidden by the ground (`visual/ward-dome`, 2026-12-01; comment in wardfx.cpp `DrawRunes`). A burst ring placed on the field's elevation sat under the mesh (`visual/spellfx-table` comment, #2808).

**Values in code:** runes are lifted 0.15 m (`kLift` in `DrawRunes`); SpellFx ground marks 6 cm along the ground normal (`PlaceMark` comment). The two differ, though the wardfx comment says "as SpellFx's ground marks".

**What to do:** lift along the surface normal; place test marks on the drawn ground (the scenario's `TerrainBelow` helper), and measure over a screen box because grass hides parts.

**From the handoff only (unverified):** knee-high grass hid a rune completely; measure a fresnel dome at its silhouette, not face-on.
