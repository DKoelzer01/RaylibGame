---
id: ui-ux.ui-menus-settings
title: Menus and settings - menus.h, GameSettings, settings.txt
kind: subsystem
area: ui-ux
topics: [ui, menus, settings]
sources: [src/space/menus.h, src/space/menus.cpp, "#341", "#1624", "#2238", "#2249"]
paths: [src/space/menus.h, src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
`src/space/menus.h/.cpp` draws the main menu, the pause menu and their pages with raylib immediate-mode buttons (not ImGui). `Menu_Main()` and `Menu_Pause()` are called between BeginDrawing/EndDrawing, handle clicks and Esc, and return a `MenuResult { action, path, address, name, password, port = 27015, maxPlayers = 8, suitColor }`.

`enum class MenuAction { None, NewGame, LoadGame, Resume, Save, SaveAndQuit, Exit, ReportBug, HostGame, JoinGame, CancelLoad }`. Tests inject one through `gMenuRequest` (#2249); the main loop takes it next frame.

**Settings:** one global `GameSettings settings`, stored in `settings.txt`. `Settings_Load()` (missing file: defaults), `Settings_Save()`, `Settings_Apply()` (to player, ship, camera, audio, foliage, frame cap). Selected fields and defaults: `mouseSensitivity 1.0`, `fov 65`, `volume 0.35`, `busVolume[7]` (v2 audio only), `subtitles 1` (0 off, 1 important, 2 all), `fpsCap 0` (uncapped), `vsync true`, `reduceMotion false`, `holdToCast false` (#2923), `doubleTapDodge true`, `terrainDetail 1` (0 Low .. 4 Ultra), `cameraSmoothing 2`, `reduceFlashing false`, `colorVision 0`, `uiScale 0` (auto; else 0.75-1.5), `keyHints 0`, `tonemap 1`, `antiAliasing 2` (MSAA 2x), `brightness 0`, `difficulty 1`, `mpName "player"`, `mpAddress "127.0.0.1:27015"`, `mpRecent` (at most 5), `mpPort 27015`, `mpMaxPlayers 8`, `playerUuid`. Passwords are never stored. Key bindings are `bind <action> <code>` lines in the same file.

**Adding a setting:** a field with a default in `GameSettings`, its line in load and save, its use in `Settings_Apply` or at the reader, a row on a settings tab (tabs 0 Graphics .. 3 Gameplay), and a check of the row layout (`ui-ux.gotcha-settings-rows-overflow`).

**Frame cap:** while the settings page is open a low cap is raised to 30 (`EffectiveFpsCap(5, true) == 30`, `EffectiveFpsCap(5, false) == 5`; unit test `Menus.TheFrameCapIsHeldAt30WhileTheSettingsPageIsOpen`, #1729).

**Text fields (#2238):** every menu field reads `Menu_ReadTextKeys()` into a `MenuTextKeys` and applies it with `Menu_EditText(value, selected, maxLen, allowed, keys)` (Ctrl+A, Ctrl+V, Backspace, Ctrl+Backspace). `kSeedChars`, `kSaveNameChars` are the allowed sets.

**Multiplayer pages (#341):** Host and Join; `Menu_MultiplayerFailed(host, why)` returns to the page with the reason; `Menu_RememberServer`.

**Saves list:** `Menu_NewSavePath()` (saves/world.sav, else the first free saves/world_N.sav), `Menu_IsWorldSave`.

`src/engine/mainmenu.h` holds only `mainMenuHandler(Scene&)`; the menus are in `src/space`.
