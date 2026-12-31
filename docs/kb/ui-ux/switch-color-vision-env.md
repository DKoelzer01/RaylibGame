---
id: ui-ux.switch-color-vision-env
title: "RAYLIBGAME_COLOR_VISION forces the colour vision palette over the setting and UiPalette_Set"
kind: switch
area: ui-ux
topics: [ui, accessibility, testing]
sources: ["src/space/uipalette.cpp:EnvMode", "src/space/uipalette.cpp:UiPalette_Set", "src/space/menus.cpp:Settings_Apply"]
paths: [src/space/uipalette.cpp, src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 coordinator-22
status: draft
---
`RAYLIBGAME_COLOR_VISION` = 0, 1 or 2 (Normal, RedGreen, BlueYellow) forces the palette mode; unset or empty leaves it to
the `colorVision` setting. It exists because benches and captures do not read settings.txt.

The env var is read once per process. While it is set, `UiPalette_Set` replaces whatever value it is given, so the
in-game setting (applied by `Settings_Apply`) and test code calling `UiPalette_Set` both keep the forced mode.

A palette assertion that switches modes (`UiPalette.*`, `GameUiPalette.*`) can therefore fail for a reason unrelated to
the code: check the environment first.
