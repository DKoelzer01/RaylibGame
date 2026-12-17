---
id: lighting.recipe-armour-default-data
title: Armour_DefaultData: a ready valid worn-armour record for tests and saves
kind: recipe
area: lighting
topics: [items, armour, tests]
sources: [src/space/armour.h:Armour_DefaultData, src/space/armour.cpp, src/engine/composed.h:Composed_MakeData]
paths: [src/space/armour.h, src/space/armour.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Lighting and Graphics
status: draft
---
`Armour_DefaultData(plate, qualityPct = 100)` (src/space/armour.h, implemented in armour.cpp) always returns a valid composed armour record string: `Composed_MakeData(plate, "fibre", plate, qualityPct)` — head and binding the plate material, handle "fibre", quality a percentage (100 default, e.g. 110 slightly above average). Use it anywhere a worn-armour record must pass item-data validation without hand-building the composed string: gamesave player records, combat tests, the net/armour-worn scenario, armour replication round-trips. Related: lighting.composed-armour (record layout and replication), lighting.item-data (validation).
