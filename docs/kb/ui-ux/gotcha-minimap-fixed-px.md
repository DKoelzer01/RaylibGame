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
verified: 2026-12-22 1bfc52a7 kb-triage-set6
status: draft
---
The minimap circle is `kMiniSize` plus `kMiniRim` in pixels and does not scale with the screen, but its anchor
`settings.hudPos[kHudMinimap]` is a screen fraction. A default x that reproduces the 1920x1080 layout exactly pushes the
circle off the right edge at narrower widths; the default was lowered for that (it still clips slightly at 1280).
When a fixed-pixel HUD element moves to fractional placement, check its default at the smallest supported window.
