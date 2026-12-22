---
id: space.gotcha-dock-aid-box-offset
title: "The dock-aid box's y repeats the flight panel's height"
kind: gotcha
area: space
topics: [hud, rocket]
sources: ["src/space/rocket.cpp:Rocket_DrawHUD"]
paths: [src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`Rocket_DrawHUD` draws the flight panel `190 + (dvLeft > 0 ? 20 : 0)` high and places the dock-aid box at
`by = 290 + 190 + (dvLeft > 0 ? 20 : 0)`. The two are separate literals: whoever grows the panel must grow `by` too, or the
dock-aid box overlaps it.
