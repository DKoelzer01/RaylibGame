---
id: ui-ux.sim-clock-and-input
title: "Fixed 60 Hz sim steps, PlayerInput and PlayerSession (and the two rules: PlayerInput only, sim time only)"
kind: subsystem
area: ui-ux
topics: [multiplayer, input, sim, determinism]
sources: [src/engine/simclock.h, src/engine/playerinput.h, src/space/playersession.h, "docs/notes/architecture.md#Multiplayer", "#304", "#821", "#1081"]
paths: [src/engine/simclock.h, src/engine/playerinput.h, src/engine/playerinput.cpp, src/space/playersession.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
**Sim clock** (`src/engine/simclock.h`): gameplay advances in fixed steps of `SimDt() = 1/60` s (`kSimHz = 60`), at most `kSimMaxSteps = 6` steps a frame (extra time is dropped and counted in `gSimDropped`, #2734). `SimTime() = gSimTick / kSimHz`, `SimTick()`, `SimAlpha()` (the fraction into the next step; the camera interpolates by it). `SimClock_BeginFrame(frameDt)` and `SimClock_EndStep()` are called by the main loop. A frame can contain zero sim steps. The player's 120 Hz collision substeps run inside each step. Benches, streaming and UI timing keep `GetTime()`.

**PlayerInput** (`src/engine/playerinput.h`): gameplay reads a `PlayerInput { enabled, held, pressed, released, look, wheel, slot }` where held/pressed/released are bit sets over `enum class Act` (Forward ... Ability, then Count; the Act tail is pinned twice: a `static_assert` in src/space/menus.cpp pins MagicSight == Count-5, Cast == Count-4, SpellPrev == Count-3, SpellNext == Count-2 and Ability == Count-1 (#3433: the magic actions sit just before the ability key), and the unit test `PlayerInputSpellKeys.PrevAndNextAreTheLastTwoActionsOnTheBrackets` (src/engine/playerinput.cpp) pins the same spell-key offsets - its name predates the ability key; a new action appended after them shifts every offset and breaks both pins). Helpers `down(Act)`, `hit(Act)`, `up(Act)`; `hit` is const and does not consume the press, so every reader of the same input sees it. `PlayerInput_Step()` is the input for the current sim step; `PlayerInput_Frame()` is for per-frame tools (mouse look is per frame). `PlayerInput_BeginFrame` and `PlayerInput_EndStep` bracket them.

**Bindings (#821):** `settings.txt` lines `bind <action> <code>`; mouse buttons are `kMouseBinding = 1000` + button. `PlayerInput_Binding`, `PlayerInput_SetBinding`, `PlayerInput_ResetBindings`, `PlayerInput_ActLabel`, `PlayerInput_BindingPressed`. Spell keys: `Act::Cast` on the backslash key (and right click while a focus is held, #2596), `Act::SpellPrev`/`SpellNext` on `[` and `]`, `Act::MagicSight` on Y, `Act::LockOn` on the middle button, `Act::Dodge` unbound, `Act::Chat` on Enter.

**Text focus (#1081):** `PlayerInput_SetTextFocus(true)` stops every keyboard binding from reaching the game while a text field has the keyboard.

**Scripted input** for scenarios: `gFakeHeld`, `gFakePressed`, `gFakeLook`, `gFakeSlot` (`ui-ux.scenario-synthetic-input`).

**PlayerSession** (`src/space/playersession.h`): per-player state `{ netId, player, inventory, survival, terrainTool, buildTool, hotbar, suit, toolWear, recipes, skills, magic, input }`. `LocalSession()` is this process's player; the old globals (`player`, `inventory`, `survival`, `buildTool`, `terrainTool`) are references into it. The server holds one per remote session. Shared, not per player: the quest book and tiers, the world, machines.

**Rule 1: gameplay reads `PlayerInput`, never raylib.** Anything a player does in the world reads `PlayerInput_Step()` or `PlayerInput_Frame()` through `Act` bits (`in.down(Act::Secondary)`, `in.hit(Act::Cast)`), never `IsKeyDown`/`IsMouseButtonDown`. Only client-side UI (menus, the game window, the map, telescope zoom, debug UI, free-fly camera) reads raylib. Why: the server steps remote players from `Input` messages carrying the same bits; rebinding and text focus work only through `Act`; scenarios can press only `Act` bits. If broken: the action works offline but not for a joined player, ignores bindings, fires while typing, and cannot be tested. Known leftover: the fishing rod reads the raw mouse button (comment in `tests/scenarios/input_rmb_consume.cpp`).

**Rule 2: sim code uses `SimTime()`/`SimTick()`/`SimDt()`, never `GetTime()`** or the frame delta. Spell code goes further: `spellcompile`, `spellrun` and `spelldeck` are integer-only and count ticks (`Deck_Ticks(ms)`, floored). If broken: behaviour depends on frame rate, server and client disagree, and scenarios (fixed dt, far faster than real time when headless) see timers expire at once or never (#1972). A frame may hold zero sim steps: after a teleport wait a step before reading `grounded`.
