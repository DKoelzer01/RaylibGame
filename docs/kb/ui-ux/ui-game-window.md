---
id: ui-ux.ui-game-window
title: The game window (Tab/E) and the HUD - gameui.h
kind: subsystem
area: ui-ux
topics: [ui, hud, inventory, imgui]
sources: [src/space/gameui.h, src/space/gameui.cpp, "docs/notes/architecture.md#Spell editor and HUD plate (#2598)", "#821", "#891", "#925", src/space/navigation.cpp]
paths: [src/space/gameui.h, src/space/gameui.cpp, src/space/navigation.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
`src/space/gameui.h/.cpp` is the in-game window: one Dear ImGui window with large tabs, opened with Tab or E at the screen last used. `enum class GameScreen { Inventory, Crafting, Quests, Skills, Team, Catalog, Research, Statistics, Tome, Spells, Count }` (Catalog only in creative; Tome and Spells only with magic).

**Draw calls:** `GameUI_PrepareFrame(world)` before ImGui (renders the inventory's player preview), `GameUI_ApplyStyleScale()` before each ImGui frame, `GameUI_Draw(world)` inside `rlImGuiBegin()/rlImGuiEnd()`, and `GameUI_DrawHUD(world)` which is plain raylib 2D (status, toasts), not ImGui.

**Early return:** `GameUI_Draw` runs `RecipeBook_Update()`, `RunCraftQueue()` and `BarterUI_Draw()`, then returns at once when the window is closed (`if (!inventoryOpen)`). A panel that must draw without the window is called before that line and guards itself.

**Free-cursor HUD interaction** (dragging widgets, a panel with a mouse) cannot be built in gameui.cpp alone: in `main.cpp` its open predicate must join both `wantLock` (frees the cursor) and `uiOpen` (stops game input and mouse look), and Esc needs a branch that leaves it. `Hud_ArrangeOn()` (#575) is the model.

**Scale:** `GameUI_Scale()` is the interface size (setting `uiScale`, auto by screen height, #891); `GameUI_HudScale()` is half of it for the HUD outside the window (#925). Use these, never fixed pixel sizes.

**Compass and minimap:** `Nav_DrawHUD` (src/space/navigation.cpp) draws both in one function: the compass first, then the minimap after the `settings.showMinimap` and `HasMap()` early returns, so a new minimap gate belongs below the compass. The readout caption in `GameUI_DrawHUD` follows `Nav_MinimapShown()` and hides itself when the minimap stops drawing. The minimap's size `kMiniSize` is fixed pixels, not scaled by `GameUI_HudScale()`.

**State and control:** `GameUI_InventoryOpen()`, `GameUI_ToggleInventory()`, `GameUI_ShowScreen(s)`, `GameUI_Screen()`, `GameUI_ShowTab(name)`, `GameUI_TextInputActive()`, `GameUI_ClosePopout()` (Esc), `GameUI_Toast(text)`, `GameUI_TierBanner(tier)`, `GameUI_OpenDatabase(itemId)`, containers `GameUI_OpenContainer(body, plot, part, partType)` / `GameUI_CloseContainer()`.

**Crafting queue:** `GameUI_QueueCraft(recipe, count)`, `GameUI_QueueRecursive`, `GameUI_QueueToHold`.

**Joined games:** the window never changes server state itself. Hooks set by main.cpp while joined: `gCreativeGive(item, count)`, `gSetGemRequest(item, data, gem)`; the spell tab calls `NetClient_SendFocusEdit`.

**Inventory layout:** `Inventory::kGrid` is 50 cells, the hotbar is cells 50-59, the off hand is cell 60 (architecture.md).

**Other tabs** live in their own files (how each is called from gameui.cpp: not read): `researchtab`, `statstab`, `tometab`, `spelltab`, `questtree`, `recipebook`. Related HUD files: `statusbar`, `hotbar`, `helpmanual`, `navigation` and `mapfeatures` (the map), `itemicons`.

**Test hooks:** `GameUI_TestHover(cell)`, `GameUI_TestClickHolding(held, cell)`, `GameUI_TestTabsTruncated()` (#2841), `GameUI_TestDrawnCells`, `GameUI_PreviewDrawn()`.

Colours that carry meaning come from `Ui()` (`ui-ux.ui-accessibility`).
