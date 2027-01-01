---
id: ui-ux.recipe-settings-page-from-scenario
title: "Recipe: check the Settings page layout headless from a scenario, in both menus"
kind: recipe
area: ui-ux
topics: [ui, menus, settings, scenarios]
sources: ["#2955", "tests/scenarios/ui_settings_rows_fit.cpp", "src/space/menus.cpp:Menu_TestSettings", "src/space/menus.cpp:SettingsPage"]
paths: [tests/scenarios/ui_settings_rows_fit.cpp, src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
No new hook is needed (pattern: scenario ui/settings-rows-fit).
- `Menu_TestSettings(tab, pause)` opens a settings tab in the pause or main menu; `Menu_SettingsLayout(contentBottom, back)` returns the last drawn page's row bottom and Back rectangle.
- Rows are sized from the previous frame's row count (`settingsRows` in SettingsPage), so wait 3 drawn frames after `Menu_TestSettings`; count `c.frame`.
- Open the pause menu with `extern int gameState; gameState = 2;`. Return to the main menu with `gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::SaveAndQuit;` and wait for `gameState == 0 && !c.body`.
- Set `s.needsWorld = false` so steps also run at the main menu.
