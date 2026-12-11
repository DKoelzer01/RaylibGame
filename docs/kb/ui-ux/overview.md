---
id: ui-ux.overview
title: UI/UX and Adventure on one page - UI, multiplayer, scenario harness, audio, spells
kind: overview
area: ui-ux
topics: [ui, multiplayer, netcode, scenarios, audio, magic, spells, accessibility]
sources: [src/engine/audio.cpp, src/engine/steamaudio.cpp, src/space/serverconsole.cpp, src/space/scenario.cpp, src/space/menus.h, src/space/gameui.h, src/engine/netproto.h, src/space/hostserver.h, src/space/netclient.h, src/space/scenario.h, src/engine/audio.h, src/space/spellhost.h, "docs/notes/architecture.md#Multiplayer", "docs/kb/INDEX.md"]
paths: [src/space/menus.h, src/space/gameui.h, src/engine/netproto.h, src/space/hostserver.h, src/space/netclient.h, src/space/scenario.h, src/engine/audio.h, src/space/spellhost.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
The area owns six parts. Each has its own cards; start with the one you touch.

**1. Menus and settings** (`src/space/menus.h/.cpp`, raylib immediate mode): main menu, pause menu, settings pages, multiplayer Host/Join pages. Settings live in `GameSettings settings` and `settings.txt`. See `ui-ux.ui-menus-settings`.

**2. The game window and HUD** (`src/space/gameui.h/.cpp`, Dear ImGui for the window, plain raylib 2D for the HUD): tabs `GameScreen { Inventory, Crafting, Quests, Skills, Team, Catalog, Research, Statistics, Tome, Spells }`; Tab or E opens it. See `ui-ux.ui-game-window`, `ui-ux.spell-editor`, `ui-ux.ui-accessibility`.

**3. Multiplayer** (authoritative server, tracker #303): transport `src/engine/net.*` over GameNetworkingSockets (only in `-DENABLE_GNS=ON` builds), wire format `src/engine/netproto.*` (`kNetProtocol`, `enum class NetMsg`), server `src/space/hostserver.*`, client `src/space/netclient.*`, abuse limits `src/space/netguard.*`, ids `src/engine/netid.h`. Gameplay runs in fixed 60 Hz steps (`src/engine/simclock.h`) and reads `PlayerInput`, never raylib keys. Server operation (menu hosting as a child process, console, admin, chat), claims and the team store: `ui-ux.net-server-admin-console`, `ui-ux.net-claims-teamstore`. Adding a message: `ui-ux.recipe-add-a-netmsg`. See `ui-ux.net-transport-roles`, `ui-ux.net-protocol`, `ui-ux.net-host-server`, `ui-ux.net-client`, `ui-ux.net-guard`, `ui-ux.sim-clock-and-input`.

**4. The scenario harness** (`src/space/scenario.h/.cpp`, scenarios in `tests/scenarios/*.cpp`): `SCENARIO("area/name")` blocks of steps with checks, run by `game.exe --scenario NAME`. Every area writes scenarios; this area owns the harness code path together with Tools and CI (`^harness/` scenarios route to Tools). See `ui-ux.scenario-harness`, `ui-ux.recipe-write-a-scenario`.

**5. Audio** (plan #1003): `src/engine/audio.*` plus mixer, spatial, scene, synth, Steam Audio, subtitles in `src/engine`; music, soundscape, footsteps, machine and creature sounds in `src/space`. The v2 engine is off unless `RAYLIBGAME_AUDIO_V2=1`. See `ui-ux.audio`.

**6. Spells** (the spell grammar, #2578; all magic is behind `RAYLIBGAME_MAGIC`): data tokens -> graph text -> compiled plan -> interpreter -> effects, with a server-side cast host and a client gate. See `ui-ux.spell-pipeline`, `ui-ux.spell-cast-flow`, `ui-ux.focus-books`, `ui-ux.magic-player-state`. Crafting, machines and essence logistics of magic belong to Progression (`ui-ux.contract-magic-split`).

**Entry points:** `src/space/main.cpp` parses the command line (`--host`, `--join`, `--scenario`, `--test-*`), calls `Scenario_PrepareArgs`, `Host_Update`, `NetClient_Update`, `GameUI_Draw`, `Menu_Main`/`Menu_Pause`, `Audio_Update` and `SpellHost_Step`. main.cpp's argv loop is a braceless `for (...) if (...)`: a new `if` before it steals its body.

**Threads:** the sim, UI, host loop and client run on the main thread in fixed steps; our net code only polls (no thread or mutex in `net.cpp`, `netproto`, `netclient`, `netguard`). Off the main thread: audio v2 voices and the reverb stream are filled in miniaudio's audio-thread callbacks (`src/engine/audio.cpp`, atomics); Steam Audio has a simulation thread (`src/engine/steamaudio.cpp`, a mutex and condition variable in, atomics out); the host encodes a join snapshot's terrain regions in a `std::async` worker from immutable snapshots (`hostserver.cpp`); the dedicated server reads stdin and tees its log on threads (`serverconsole.cpp`); the scenario watchdog thread ends a hung run (`scenario.cpp`, #1422).

**Data files:** `settings.txt` (next to the game), `resources/data/spelltokens.txt`, `spellfx.txt`, `spellicons.txt`, `foci.txt`, `tome.txt`, `aspects.txt`, `mana.txt`, `subtitles.txt`, `music.txt`, `ambience.txt`; lists under `tools/ci/` (`protocol_reservations.txt`, `scenario_owners.txt`, `scenario_map.txt`, `known_failures.txt`).

**Not here:** fluids are not replicated (`water.contract-multiplayer`); factory replication code is Progression's although it rides this protocol.
