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
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
**Symptom:** on a settings tab the last rows are drawn over or below the Back button (#512 in 2026-11; again #2955 when Hold to cast became the Gameplay tab's 11th row).

**Cause:** the page sized its rows for 5 rows plus a note, whatever the tab held.

**State on staging:** rows are sized by the tab's own row count; unit test `Menus.SettingsRowsShrinkSoTheTallestTabFitsAboveBack` (1080p numbers: Back at 994 px, rows from 394 px). `Menu_SettingsLayout(contentBottom, back)` reports the last drawn page, and `game.exe --shot-settings` (`Menu_TestSettings(tab, pause)`, which clamps tab to 0..(int)SettingsTab::Count - 1; the tabs live in `enum class SettingsTab` in src/space/menus.cpp, so read the range there instead of a hand-written list) checks rows end above Back. Its screenshot loop in src/space/main.cpp is hardcoded to tabs 0 to 4 (graphics to gameplay), so it does not visit the Interface tab. Scenario `ui/settings-rows-fit` (tests/scenarios/ui_settings_rows_fit.cpp) runs the same check headless on all 6 tabs in both menus (ui-ux.recipe-settings-page-from-scenario).

**Do:** after adding a row, extend that unit test's row counts if the tab grew past them and look at a capture of that tab (`--shot-settings` for the first five) in both the main and the pause menu. Not checked by anyone yet: 1280x720 (the handoff says `--window` did not change the size in `--shot-settings`).
