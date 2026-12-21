---
id: ui-ux.gotcha-settings-rows-overflow
title: A new settings row can push rows past the Back button
kind: gotcha
area: ui-ux
topics: [ui, menus, settings]
sources: ["#512", "#2955", src/space/menus.h:Menu_SettingsLayout, src/space/menus.cpp]
paths: [src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893zz
status: reviewed
---
**Symptom:** on a settings tab the last rows are drawn over or below the Back button (#512 in 2026-11; again #2955 when Hold to cast became the Gameplay tab's 11th row).

**Cause:** the page sized its rows for 5 rows plus a note, whatever the tab held.

**State on staging:** rows are sized by the tab's own row count; unit test `Menus.SettingsRowsShrinkSoTheTallestTabFitsAboveBack` (1080p numbers: Back at 994 px, rows from 394 px). `Menu_SettingsLayout(contentBottom, back)` reports the last drawn page, and `game.exe --shot-settings` (`Menu_TestSettings(tab, pause)`, which clamps tab to 0..(int)SettingsTab::Count - 1; the tabs live in `enum class SettingsTab` in src/space/menus.cpp, so read the range there instead of a hand-written list) checks rows end above Back.

**Do:** after adding a row, extend that unit test's row counts if the tab grew past them and look at a `--shot-settings` capture of that tab in both the main and the pause menu. Not checked by anyone yet: 1280x720 (the handoff says `--window` did not change the size in `--shot-settings`).
