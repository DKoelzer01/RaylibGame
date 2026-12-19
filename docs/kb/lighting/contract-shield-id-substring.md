---
id: lighting.contract-shield-id-substring
title: Shield behaviour is keyed by item-id substring, not by a per-item table
kind: contract
area: lighting
topics: [combat, items, shields]
sources: [src/space/defense.cpp:Shield_Of, src/space/combat.cpp:Combat_IsShield, "#4235"]
paths: [src/space/defense.cpp, src/space/combat.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 3bf9ec21 delegate-research-rows-4235-a
status: draft
---
Shield behaviour is keyed by item-id substring, not a per-item table.

`Shield_Of` (`src/space/defense.cpp:42`) returns the round-shield spec (`kRound`) for any item id containing `shield` that does
not contain `heat_shield`; `buckler` and `tower_shield` have their own substrings, and are checked first, so an id containing
both `buckler` and `shield` is a buckler.

`Combat_IsShield` (`src/space/combat.cpp:64`) is `Shield_Of(id) != nullptr` when `Combat4_On()` (default on), else the
hard-coded `id == "wooden_shield"`.

A new shield item (e.g. `steel_shield`, #4235) therefore blocks with no behaviour code while Combat4 is on, and does NOT on the
legacy off path; do not build features on the off path (see lighting.switch-combat-steps).
