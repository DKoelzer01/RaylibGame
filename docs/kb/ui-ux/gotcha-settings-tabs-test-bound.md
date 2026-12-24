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
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
The scenario ui/settings-rows-fit (tests/scenarios/ui_settings_rows_fit.cpp) checks, for each tab in kTabs[], that its rows end at or above Back in the pause menu and the main menu. The tab list is hardcoded in the scenario: kTabs[] names graphics, controls, keys, audio, gameplay, interface, and both menu steps loop with ++st.tab < 6. The authoritative list is enum class SettingsTab in src/space/menus.cpp (Graphics, Controls, Keys, Audio, Gameplay, Interface, then Count), and Menu_TestSettings clamps an out-of-range index to the last tab. A tab added to SettingsTab after Interface has index 6, which the loops never reach, so it is not checked. When a settings tab is added: append its lowercase name to kTabs[] and raise both < 6 bounds. The --shot-settings loop in src/space/main.cpp has its own list, which stops at gameplay. Related: ui-ux.gotcha-settings-rows-overflow.
