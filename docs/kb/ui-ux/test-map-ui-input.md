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
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
**Unit tests (hosted CI):** `Menus.AJoinedGamesCacheIsNotAWorldToHost`, `Menus.TheFrameCapIsHeldAt30WhileTheSettingsPageIsOpen`, `Menus.SettingsRowsShrinkSoTheTallestTabFitsAboveBack`; `PlayerInputTextFocus.TypingKeepsKeyboardBindingsFromTheGame`, `PlayerInputTextFocus.ReleasesAreGatedLikePressesAndHolds`, `PlayerInputSpellKeys.PrevAndNextAreTheLastTwoActionsOnTheBrackets` (a new `Act` goes before these two), `HoldLatch.*` (3); `UiPalette.*` (3); `Hotbar.TheHandFollowsTheSelectedSlotWhenItsStackLeaves`; `SpellTab.DrawsAndInscribesAWand`.

**Scenarios**
- `ui/*` (15): `ui-ux.test-map-ui-scenarios`.
- `input/rmb-telescope`, `input/rmb-bucket`, `input/rmb-food`, `input/rmb-shield`, `input/rmb-ground`, `input/rmb-torch` (one file, `input_rmb_consume.cpp`; tags `input, rmb, world`; #1716: what a held right click does per item).
- `player/double-tap-fly`, `survival/creative-invulnerable` (tag `skills`), `quests/campfire-no-screen` (`quests, machines, craft`), `adventure/ruin-cache` (`adventure, ui, world`), `hazards/cave-gas` (`caves, hazards, survival`), `hazards/heat-depth` (`hazards, survival, world`), `hazards/cave-gas-view` (`visual`: local only).
- Saves: `saves/roundtrip`, `saves/golden-load`, `saves/migrate`, `saves/frame-jump`, `saves/server-player`; `saves/golden-write` is a producer (tag `local`), not a gate.
What these assert was not re-read in the verify pass: read the file's header comment.

**Self tests with flags:** `--shot-settings` (rows above Back), `--test-saves`, `--test-mp-menu`, `--test-inv-cursor`, `--test-container-cursor` (names from the draft; only `Menu_TestSettings`, `Menu_TestSaves`, `Menu_TestMultiplayer` and `GameUI_TestContainerCursor` were confirmed).

**Runner map (`tools/ci/scenario_map.txt`):** `navigation|mapfeatures|gameui|hotbar|statusbar|uipalette|itemicons` select `ui/map-live,ui/status-bar`; `player*` (so `playerinput`, `playersession`) selects `tag:frames,tag:world`; `spelleditor|spelltab|spellstyle|spellicons` select `ui/spell-editor`; `menus` and `commandline` match no line (DEFAULT `tag:world`, which holds most `ui/*`).

**Known failure:** `ui/map-live` (#2423; nightly only).
