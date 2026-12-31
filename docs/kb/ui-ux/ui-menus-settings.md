---
id: ui-ux.ui-menus-settings
title: Menus and settings - menus.h, GameSettings, settings.txt
kind: subsystem
area: ui-ux
topics: [ui, menus, settings]
sources: [src/space/menus.h, src/space/menus.cpp, "#341", "#1624", "#2238", "#2249", "#1080", src/space/gameui.cpp]
paths: [src/space/menus.h, src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
`src/space/menus.h/.cpp` draws the main menu, the pause menu and their pages with raylib immediate-mode buttons (not ImGui). `Menu_Main()` and `Menu_Pause()` are called between BeginDrawing/EndDrawing, handle clicks and Esc, and return a `MenuResult { action, path, address, name, password, port = 27015, maxPlayers = 8, suitColor }`.

`enum class MenuAction { None, NewGame, LoadGame, Resume, Save, SaveAndQuit, Exit, ReportBug, HostGame, JoinGame, CancelLoad }`. Tests inject one through `gMenuRequest` (#2249); the main loop takes it next frame.

**Settings:** one global `GameSettings settings`, stored in `settings.txt`. `Settings_Load()` (missing file: defaults), `Settings_Save()`, `Settings_Apply()` (to player, ship, camera, audio, foliage, frame cap). Selected fields and defaults: `mouseSensitivity 1.0`, `fov 65`, `volume 0.35`, `busVolume[8]` (v2 audio only), `subtitles 1` (0 off, 1 important, 2 all), `fpsCap 0` (uncapped), `vsync true`, `reduceMotion false`, `holdToCast false` (#2923), `doubleTapDodge true`, `terrainDetail 1` (0 Low .. 4 Ultra), `cameraSmoothing 2`, `reduceFlashing false`, `colorVision 0`, `uiScale 0` (auto; else 0.75-1.5), `keyHints 0`, `tonemap 1`, `antiAliasing 2` (MSAA 2x), `brightness 0`, `difficulty 1`, `mpName "player"`, `mpAddress "127.0.0.1:27015"`, `mpRecent` (at most 5), `mpPort 27015`, `mpMaxPlayers 8`, `playerUuid`. Passwords are never stored. Key bindings are `bind <action> <code>` lines in the same file.

**Adding a setting:** gameplay modules read the settings global directly - there are no getters: `extern GameSettings settings;` (src/space/menus.h:75); viewmodel.cpp:140-141 reads `settings.handBob` and `settings.reduceMotion` every frame and slideshow.cpp:96 reads `settings.reduceMotion`. Adding a setting is: a struct field with its default (`bool reduceMotion = false;` menus.h:43), a toggle row in the menu (menus.cpp:389 "Reduce motion"; tabs are `enum class SettingsTab` in menus.cpp, check the row layout `ui-ux.gotcha-settings-rows-overflow`), a load key (menus.cpp:451 `else if (!strcmp(key, "reducemotion")) settings.reduceMotion = v != 0.0f;`), and - when the setting drives player-visible state - an Apply copy (menus.cpp:569 `player.smoothMotion = settings.reduceMotion;`). Save serializes the struct (menus.cpp:484). Load sets only the keys present in the file, so an older save missing the new key keeps the struct default.

**One value per key:** `Settings_Load` reads each line with `fscanf(f, " %63s %63s", key, val)`, so a setting with two numbers (an x/y screen position) needs two keys, such as `<name>_x` and `<name>_y`.

**Saved positions of draggable UI:** the precedent is `GameSettings::tabWin[4]` (#1080): the game window's x, y, width and height as screen fractions, saved as `tabwin_0` .. `tabwin_3`, clamped to 0..1 on load. gameui.cpp places the window from it on opening and saves it after a move or resize once the mouse button is up.

**Frame cap:** while the settings page is open a low cap is raised to 30 (`EffectiveFpsCap(5, true) == 30`, `EffectiveFpsCap(5, false) == 5`; unit test `Menus.TheFrameCapIsHeldAt30WhileTheSettingsPageIsOpen`, #1729).

**Text fields (#2238):** every menu field reads `Menu_ReadTextKeys()` into a `MenuTextKeys` and applies it with `Menu_EditText(value, selected, maxLen, allowed, keys)` (Ctrl+A, Ctrl+V, Backspace, Ctrl+Backspace). `kSeedChars`, `kSaveNameChars` are the allowed sets.

**Multiplayer pages (#341):** Host and Join; `Menu_MultiplayerFailed(host, why)` returns to the page with the reason; `Menu_RememberServer`.

**Saves list:** `Menu_NewSavePath()` (saves/world.sav, else the first free saves/world_N.sav), `Menu_IsWorldSave`.

`src/engine/mainmenu.h` holds only `mainMenuHandler(Scene&)`; the menus are in `src/space`.
