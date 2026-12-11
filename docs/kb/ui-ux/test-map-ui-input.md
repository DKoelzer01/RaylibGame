---
id: ui-ux.test-map-ui-input
title: Tests that guard menus, input, player state and saves (ui/* scenarios are in test-map-ui-scenarios)
kind: test-map
area: ui-ux
topics: [ui, input, testing, scenarios]
sources: [tests/scenarios/input_rmb_consume.cpp, src/space/menus.cpp, src/engine/playerinput.cpp, src/space/uipalette.cpp, src/space/hotbar.cpp, tools/ci/known_failures.txt, tools/ci/scenario_map.txt]
paths: [tests/scenarios, src/space/menus.cpp, src/engine/playerinput.cpp, src/space/uipalette.cpp, tools/ci/scenario_map.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Unit tests (hosted CI):** `Menus.AJoinedGamesCacheIsNotAWorldToHost`, `Menus.TheFrameCapIsHeldAt30WhileTheSettingsPageIsOpen`, `Menus.SettingsRowsShrinkSoTheTallestTabFitsAboveBack`; `PlayerInputTextFocus.TypingKeepsKeyboardBindingsFromTheGame`, `PlayerInputTextFocus.ReleasesAreGatedLikePressesAndHolds`, `PlayerInputSpellKeys.PrevAndNextAreTheLastTwoActionsOnTheBrackets` (a new `Act` goes before these two), `HoldLatch.*` (3); `UiPalette.*` (3); `Hotbar.TheHandFollowsTheSelectedSlotWhenItsStackLeaves`; `SpellTab.DrawsAndInscribesAWand`.

**Scenarios**
- `ui/*` (15): `ui-ux.test-map-ui-scenarios`.
- `input/rmb-telescope`, `rmb-bucket`, `rmb-food`, `rmb-shield`, `rmb-ground`, `rmb-torch` (one file, `input_rmb_consume.cpp`; tags `input, rmb, world`; #1716): with the item held, right click (`gFakeHeld`) on a chest, furnace, campfire or bed opens its screen (the bed becomes the spawn) and the item's own right-click action does not fire; on bare ground the item's action fires and no screen opens. Not covered: the fishing rod (raw mouse button) and the ladder.
- `player/double-tap-fly` (#1562; tag `skills`): creative: one tap jumps, a double tap toggles flying; survival: never flies. `survival/creative-invulnerable` (#1561; `skills`): creative takes no damage from a 500-point hit, no oxygen or a 40 m fall.
- `quests/campfire-no-screen` (#1728; `quests, machines, craft`): a campfire fires a crucible without its screen ever opening, and the quest task counts it.
- `adventure/ruin-cache` (#2072; `adventure, ui, world`): E held opens a cache by power (charge spent once), a vault by crowbar (kept) and a keyed cache (key spent); each stays sealed without its opener.
- `hazards/cave-gas` (#1472; `caves, hazards, survival`; `s.realTime`): a CO2 pocket warns at least 0.5 s before the gas and drains oxygen 3x; methane with a torch blasts exactly once. `hazards/heat-depth` (#1472; `hazards, survival, world`): heat level 1 at 300 m, 2 at 600 m; the cooling vest and the thermal regulator stop the harm. `hazards/cave-gas-view` (`hazards, survival, visual`; Planet): the same on seed-42 pockets, with a capture for a person to judge.
- Saves: `ui-ux.test-map-net-scenarios`.

**Self tests with flags** (each string is in `main.cpp`): `--shot-settings` (rows above Back), `--test-saves`, `--test-menus`, `--test-mp-menu`, `--test-inv-cursor`, `--test-container-cursor`.

**Runner map (`tools/ci/scenario_map.txt`):** `navigation|mapfeatures|gameui|hotbar|statusbar|uipalette|itemicons` select `ui/map-live,ui/status-bar`; `player*` (so `playerinput`, `playersession`) selects `tag:frames,tag:world`; `spelleditor|spelltab|spellstyle|spellicons` select `ui/spell-editor`; `menus` and `commandline` match no line (DEFAULT `tag:world`, which holds most `ui/*`).

**Known failure:** `ui/map-live` (#2423; nightly only).
