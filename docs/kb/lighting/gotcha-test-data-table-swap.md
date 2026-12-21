---
id: lighting.gotcha-test-data-table-swap
title: Unit tests that swap a data table leave it swapped for later tests
kind: gotcha
area: lighting
topics: [tests, data]
sources: [src/space/armour.cpp:Armour_Load, src/space/gamesave.cpp]
paths: [src/space/armour.cpp, src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`Armour_LoadText` (and similar `LoadText` loaders) replace a process-wide table, and gtest runs all suites in one process. A test that loads its own rows must reload the real file at the end (`armour.cpp`'s `ArmourTablesGuard` calls `Armour_Load()`); a test that depends on the real data should reload it first. Seen: `GymKit.DrawArmourIsCapped` failed in a filtered run because Armour tests had left their rows loaded. Also: `PlayerRecord_Write/Read` use `RecordTarget{local=false}`, so lines written under `if (t.local)` in gamesave.cpp (suit, armour_worn) are not covered by a PlayerRecord round trip; test them through `WritePlayerLines` with a local target.
