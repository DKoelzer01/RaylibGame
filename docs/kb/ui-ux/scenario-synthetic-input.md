---
id: ui-ux.scenario-synthetic-input
title: Synthetic input in scenarios (never real keys or mouse) - gFakeHeld, gFakePressed, gFakeLook, gFakeSlot
kind: subsystem
area: ui-ux
topics: [scenarios, input, testing]
sources: ["CLAUDE.md machine slot (user 2026-11-30)", src/engine/playerinput.h, src/space/scenario.h, tests/scenarios/input_rmb_consume.cpp, src/space/menus.h:gMenuRequest, src/space/gameui.h, "#1216", "#1219", "#2369", "#2249"]
paths: [src/engine/playerinput.h, src/engine/playerinput.cpp, src/space/scenario.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
A scenario cannot press real keys. It scripts the same `Act` bits the game reads (`src/engine/playerinput.h`):

- `gScenarioInput = true` (`scenario.h`, #1216): the game takes gameplay input during the run. Bench runs ignore gameplay input otherwise. Clear it at the end.
- `gFakeHeld |= 1ull << (int)Act::Secondary;` holds an action until you clear the bit (`gFakeHeld = 0`).
- `gFakePressed` (#2369): actions pressed this frame, as `PlayerInput_BindingPressed` sees them; cleared by the next `PlayerInput_BeginFrame`, so set it every frame you want a press.
- `gFakeLook`: a look delta. `gFakeSlot` (#1219): selects a hotbar slot.

Pattern (the six `input/rmb-*` scenarios in `tests/scenarios/input_rmb_consume.cpp`): settle, set `gScenarioInput`, give the item, hold `Act::Secondary` for some steps, check the effect, clear both globals.

**UI without input:** `gMenuRequest` (a menu action as if clicked, #2249; `ui/cancel-load`), `Menu_TestSettings`, `Menu_TestJoinAddress` and `Menu_TestEditText` with `MenuTextKeys` frames (`ui/join-field`), `LoadCancel_Inject` (`ui/cancel-load`), `CommandLine_Submit` (`ui/chat-history`), `GameUI_ShowTab(name)`, `GameUI_ShowScreen`, `GameUI_TestHover`, `GameUI_TestClickHolding`, `GameUI_TestTabsTruncated`.

**Rule (user, 2026-11-30, after spike S6 of #2589 typed and clicked into the user's session):** nothing an agent runs may type or click into the desktop: no SendKeys, SendInput, computer-use or desktop-control tools; game windows open unfocused. UI that needs a test exposes a test hook or a pure model (the spell editor: scenario `ui/spell-editor` drives `spelleditor.*`, not the canvas mouse). A breach is an incident for `docs/notes/incidents.md`.

**Limits:** only actions bound through `Act` can be pressed; code that reads the raw mouse button (the fishing rod) cannot be driven. ImGui widgets are not clicked by any test: test the model behind them (`ui-ux.spell-editor`). A sim step may not happen every frame, so hold an input for several frames before checking.
