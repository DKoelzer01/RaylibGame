---
id: ui-ux.gotcha-q-key-shared-actions
title: "Q is bound to four actions; each call site must gate by context or two fire at once"
kind: gotcha
area: ui-ux
topics: [input, bindings, building]
sources: ["src/engine/playerinput.cpp:kDefault", "src/space/gameui.cpp:DepositKeyAllowed", src/space/main.cpp, src/space/shapepicker.cpp, "#3406", "#821"]
paths: [src/engine/playerinput.cpp, src/space/gameui.cpp, src/space/main.cpp, src/space/shapepicker.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e coordinator-22
status: draft
---
By default `KEY_Q` is bound to `Act::Deposit`, `Act::OffHandUse`, `Act::DropItem` and `Act::ShapePicker` (the kDefault table in src/engine/playerinput.cpp). Nothing in the binding table separates them; the call sites do, except Deposit and DropItem, which are both read in the game window with neither call excluding the other:

- OffHandUse (src/space/main.cpp) needs the game window closed and `!buildTool.active`.
- Deposit (src/space/gameui.cpp) goes through `DepositKeyAllowed(nChests, buildTool.active)`.
- DropItem is read by the game window.
- ShapePicker is the build mode's hold-Q (src/space/shapepicker.cpp).

A new action on Q, or a new use of one of these, needs its own context gate. Bindings are user-rebindable (#821), so do not assume the actions share a key.

ShapePicker in a scenario: `ShapePicker::Frame` sets `open = true` on every frame the key is held, so `Close()` while
the `gFakeHeld` bit is still set is undone on the next frame. Clear the bit first (the release edge closes a press of
0.3 s or more; a shorter one pins the panel), then call `Close()` if it must be shut.
