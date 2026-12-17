---
id: ui-ux.gotcha-scenario-input-quirks
title: Scenario input: BindingPressed keys ignore scripted holds; tmpfile() fails on Windows
kind: gotcha
area: ui-ux
topics: [scenarios, input]
sources: ["src/engine/playerinput.cpp", "tests/scenarios/build_free_storage.cpp", "#3289"]
paths: [src/engine/playerinput.cpp, src/space/main.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
(unverified; one session's observation on a branch.) Scripted holds (`gFakeHeld`) reach the per-frame PlayerInput
(held/pressed/released bits, so `in.hit(Act::Secondary)` works). Key handling in main.cpp's loop that calls
`PlayerInput_BindingPressed(Act::X)` (for example `Act::Inventory` toggling the game window) did not react to a scripted Tap
in build/free-storage: the window stayed open. In a scenario call the action itself (`GameUI_ToggleInventory`) and say so in
a comment. Also `tmpfile()` returned null in a Windows scenario run (it writes in the drive root): use a scratch file under
build/ (`fopen(..., "w+b")`, then remove).
