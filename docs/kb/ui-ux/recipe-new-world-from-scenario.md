---
id: ui-ux.recipe-new-world-from-scenario
title: Start a New World from a scenario without the New World screen
kind: recipe
area: ui-ux
topics: [scenarios, menus]
sources: ["src/space/menus.h:gMenuRequest", "src/space/main.cpp (menu request pickup)", "src/engine/world.h:WorldGenSettings", "tests/scenarios/ui_cancel_load.cpp"]
paths: [src/space/main.cpp, src/space/menus.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`--test-menus` starts at the title screen with no world (the auto-gen is skipped). A scenario clicks New World by setting
the global request: `gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::NewGame;`. The main loop picks it up when
no menu is pending and clears it at once, so a stale request cannot re-trigger. With benchMenus active the loop auto-selects
Create after about 20 frames using `worldGen.seed`, so set `worldGen.seed = <n>;` (WorldGenSettings::seed, 0 = random)
BEFORE the click; the Create block then regenerates the world. `tests/scenarios/ui_cancel_load.cpp` is the model; no test hook
in src/ is needed. (The 20-frame figure is from the proposal, 2026-12-05; main.cpp has moved.) (unverified)
