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
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Symptom:** a rune, ring or scorch mark on the ground flickers, sinks into the terrain, or is missing in a capture.

**Cause:** these draws test depth without writing it, and the drawn terrain mesh differs from the sampled surface by centimetres. A rune 3 cm up was hidden by the ground (`visual/ward-dome`, 2026-12-01; comment in wardfx.cpp `DrawRunes`). A burst ring placed on the field's elevation sat under the mesh (`visual/spellfx-table` comment, #2808).

**Values in code:** runes are lifted 0.15 m (`kLift` in `DrawRunes`); SpellFx ground marks 6 cm along the ground normal (`PlaceMark` comment).

**What to do:** lift along the surface normal; place test marks on the drawn ground (the scenario's `TerrainBelow` helper); measure over a screen box (`lighting.gotcha-luminance-checks`).

**Also:** knee-high grass hid a rune completely: `visual/ward-dome` turns foliage off for its rune steps. The rune's longest invisibility was a render-space matrix built a frame early, not lift (`lighting.inv-render-matrix-at-draw`): rule that out first.
