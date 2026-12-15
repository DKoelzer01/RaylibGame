---
id: ui-ux.gotcha-settings-tabs-test-bound
title: The ui/settings-rows-fit scenario hardcodes the settings tab count
kind: gotcha
area: ui-ux
topics: [ui, menus, settings, scenarios, testing]
sources: ["#3893", tests/scenarios/ui_settings_rows_fit.cpp, src/space/menus.cpp:Menu_TestSettings, src/space/menus.cpp:SettingsTab]
paths: [tests/scenarios/ui_settings_rows_fit.cpp, src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893l
status: draft
---
The scenario ui/settings-rows-fit (tests/scenarios/ui_settings_rows_fit.cpp) checks that every Settings tab's rows end at or above Back in the pause menu and the main menu, but the tab list is hardcoded in the scenario: kTabs[] names graphics, controls, keys, audio, gameplay, and both menu steps loop with ++st.tab < 5. The authoritative list is enum class SettingsTab in src/space/menus.cpp (Graphics, Controls, Keys, Audio, Gameplay, then Count), and Menu_TestSettings clamps an out-of-range index to the last tab. Adding a tab to SettingsTab without touching the scenario leaves the new tab unchecked and the scenario still passes. When a settings tab is added: append its lowercase name to kTabs[] and raise both < 5 bounds. Related: ui-ux.gotcha-settings-rows-overflow.
