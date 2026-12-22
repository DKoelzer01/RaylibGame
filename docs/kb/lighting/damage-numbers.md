---
id: lighting.damage-numbers
title: Floating damage numbers: one ring, three emit sites, drawn before the HUD
kind: subsystem
area: lighting
topics: [combat, ui, damage]
sources: [src/space/damagenumbers.cpp:DamageNumbers_Spawned, src/space/damagenumbers.h, "#3388"]
paths: [src/space/damagenumbers.cpp, src/space/damagenumbers.h, src/space/combat.cpp, src/space/animals.cpp, src/space/ranged.cpp, src/space/netclient.cpp, resources/data/damage_colours.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Lighting and Graphics
status: draft
---
`damagenumbers.cpp` holds a ring of 64 `DamageNumber` (life 0.8 s, real time via `GetFrameTime`). Spawn records nothing when the setting `damageNumbers` is off (#3473) or when `value <= 0.0f && extra <= 0.0f`, and the same setting gates Update/Draw in main.cpp (after `Avatar_DrawNameplates`, before the HUD). Scenarios count spawns with `DamageNumbers_Spawned` after `DamageNumbers_Reset` (Reset clears the ring and the spawned counter). Positions are body-local with the body's netId (`Planetoid::findNet(id)->toWorldD` each frame); body 0 = absolute world.

**Emit sites.** (1) Dealt: `MeleeFrame` and `ranged.cpp:PlayerShotEvent`: host/single player use the real `dealt` from `Animals_HitEvent(i, e, &dealt)`, split into two components by raw share (`DamageNumbers_Split`); a joined client predicts with `Damage_Apply` and `ResistOf` (no crit: the server rolls, `Crit_RollAuthoritative`). (2) Taken: the `Combat_Damage` wrapper via `DamageNumbers_Taken` (local session only; the gate is the whole rule: `r.dealt > 0.0f && !r.dodged && !r.parried` in combat.cpp — a hit that dealt nothing, was dodged or was parried spawns no number). (3) `netclient` `NetMsg::Damage` (type `DamageType::Count` = unknown colour, pre-resistance amount). Colours: `damage_colours.txt`. Sizes scale with screen height / 1080, not the HUD scale. Taken numbers do not rise (a rising one reached the crosshair). Scenario `ui/damage-numbers`.

**Tests.** Unit tests drive the ring directly: `DamageNumbers_Reset` (clears the ring and the spawned counter), `Live`, `Spawned`, `At(slot)` (nullptr outside the ring range); existing test `DamageNumbers.RingOverwritesOldest`. Compare spawned values against `DamageNumbers_Split`'s own output with `EXPECT_NEAR`, not hardcoded floats: the split is float arithmetic and literals drift by an ULP.
