---
id: ui-ux.gotcha-wheel-fans-out
title: The wheel is sampled once per frame and fans out to every consumer: a new bare-wheel action fires with the hotbar scroll
kind: gotcha
area: ui-ux
topics: [input, hotbar, ui]
sources: [src/engine/playerinput.cpp:PlayerInput_BeginFrame, src/space/hotbar.cpp:Hotbar_Update, src/space/buildtool.h:Interact_FilterRmb, src/space/belttool.cpp:BeltTool_Update, "#227"]
paths: [src/engine/playerinput.cpp, src/space/hotbar.cpp, src/space/buildtool.cpp, src/space/belttool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 2b63374d kb-uiux-open-cards-3893c
status: draft
---
The mouse wheel enters gameplay once per frame: `PlayerInput_BeginFrame` samples it into `PlayerInput.wheel` (src/engine/playerinput.cpp); it adds up until a step takes it. Every consumer that receives the same `PlayerInput` sees the same wheel click: `Interact_FilterRmb` (src/space/buildtool.h) strips only RMB, so a filtered copy carries the wheel through unchanged. `Hotbar_Update` (src/space/hotbar.cpp) scrolls the selected slot on a bare wheel (#227), suppressed with Ctrl/Alt held (the Down and FreeLook actions), while piloting or while `telescope.active`; the build and belt tools' wheel paths need Ctrl/Alt (`BeltTool_Update` toggles `beltMode` over a conveyor; the build tool steps through shapes). UI-layer readers bypass it: the game window's slot rules (gated by hover) use the UI's own wheel, and the map zoom, the telescope zoom and the menu lists call `GetMouseWheelMove` directly.

Gotcha: no consumer cancels the wheel for the others. A new bare-wheel action active at the same time as the hotbar fires on the same single click: the slot changes and the new action happens. Gate a new wheel consumer against the hotbar's active state, and check every bare-wheel reader before adding one.