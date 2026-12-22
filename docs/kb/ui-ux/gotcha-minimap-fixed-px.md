---
id: ui-ux.gotcha-minimap-fixed-px
title: "The minimap is a fixed pixel size: check a fractional default position at the smallest window"
kind: gotcha
area: ui-ux
topics: [hud, settings]
sources: ["src/space/navigation.cpp:Nav_MinimapRect", "src/space/menus.h", "#575"]
paths: [src/space/navigation.cpp, src/space/menus.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
The minimap circle is `kMiniSize` plus `kMiniRim` in pixels and does not scale with the screen, but its anchor
`settings.hudPos[kHudMinimap]` is a screen fraction. The x that reproduces the old 1920x1080 layout (0.9375) would push the
circle off the right edge at narrower widths; the default is 0.92, which still clips slightly at 1280.
When a fixed-pixel HUD element moves to fractional placement, check its default at the smallest supported window.
