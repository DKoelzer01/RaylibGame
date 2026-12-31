---
id: ui-ux.gotcha-text-focus-hotkeys
title: Typing in a text field fires game hotkeys unless text focus is set
kind: gotcha
area: ui-ux
topics: [ui, input, chat]
sources: ["#1081", src/engine/playerinput.h:PlayerInput_SetTextFocus, src/engine/playerinput.cpp, src/space/gameui.h:GameUI_TextInputActive]
paths: [src/engine/playerinput.cpp, src/space/gameui.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Symptom (#1081, closed, playtest confirmed):** typing `/gm` in chat opened the map; any text field let letters trigger bound actions.

**Cause:** bindings were read while a text field had the keyboard.

**Fix:** `PlayerInput_SetTextFocus(bool)`: while set, no keyboard binding reaches the game (presses, holds and releases are all gated; mouse bindings are not). Unit tests `PlayerInputTextFocus.TypingKeepsKeyboardBindingsFromTheGame` and `PlayerInputTextFocus.ReleasesAreGatedLikePressesAndHolds`. The game window reports its own fields through `GameUI_TextInputActive()`.

**Do:** a new text field (chat, a name, a search box, a number typed by hand) must take part in this: ImGui fields through the window's text-input state, menu fields through `Menu_ReadTextKeys`/`Menu_EditText`. Also guard UI shortcuts yourself: the spell editor's Delete key checks ImGui's `WantTextInput`. Prefer controls without a text field where a number is enough (the editor uses `DragInt` with NoInput so Tab and E still close the window).

**Picking a new hotkey:** read `kDefault` in src/engine/playerinput.cpp first; most letters are taken (R is `Act::Rotate`, the build tool's rotate). A UI-only window that reads a raw key with `IsKeyPressed` gates it on `!PlayerInput_TextFocus()`.
