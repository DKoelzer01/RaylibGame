---
id: ui-ux.recipe-typed-line-panel
title: "A typed-line panel: copy the command line window"
kind: recipe
area: ui-ux
topics: [ui, input, imgui]
sources: ["src/space/commandline.cpp", "src/space/gameui.cpp:GameUI_TextInputActive", "tests/scenarios/ui_chat_history.cpp"]
paths: [src/space/commandline.cpp, src/space/gameui.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
A new in-game panel with a text field follows src/space/commandline.cpp.

1. **Open gate:** do not open when it is already open, or when `GameUI_InventoryOpen()` or `GameUI_TextInputActive()` is true.
2. **Window:** ImGui `Begin`, positioned with `SetNextWindowPos` from the bottom left, scaled by `GameUI_HudScale()`; set the window font scale to `GameUI_HudScale() / GameUI_Scale()` because the style's fonts are sized for the menus.
3. **Focus:** call `ImGui::SetKeyboardFocusHere()` once, on the first drawn frame after opening.
4. **Input:** `ImGui::InputText` with `ImGuiInputTextFlags_EnterReturnsTrue`.
5. **Close:** `ImGui::IsKeyPressed(ImGuiKey_Escape)` inside the window.

`GameUI_TextInputActive()` is ImGui's `WantTextInput`, and main.cpp's gameplay input block and `PlayerInput_SetTextFocus` check it, so game input stops while the field has focus.

**Test:** tests/scenarios/ui_chat_history.cpp drives the shell through `CommandLine_Submit` and checks windows with `ImGui::FindWindowByName`; typing is not simulated.
