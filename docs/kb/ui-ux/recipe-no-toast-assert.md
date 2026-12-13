---
id: ui-ux.recipe-no-toast-assert
title: "Asserting no toast in a scenario: record GameUI_TestToastCount before the event, compare after"
kind: recipe
area: ui-ux
topics: [toasts, scenarios, testing, gameui]
sources: [src/space/gameui.h:GameUI_TestToastCount, src/space/gameui.cpp:GameUI_Toast, tests/scenarios/creatures_lurker.cpp, tests/scenarios/creatures_ooze.cpp, "#4024"]
paths: [src/space/gameui.h, src/space/gameui.cpp, tests/scenarios/creatures_lurker.cpp, tests/scenarios/creatures_ooze.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df p2-3893-cards-batch9
status: draft
---
**The hook.** GameUI_TestToastCount() (declared in src/space/gameui.h, defined in src/space/gameui.cpp) returns a process-wide counter that GameUI_Toast increments on every call. It is test-only (#4024) and pinned by the unit test GameUIToastSeam.CountsEveryToast in gameui.cpp. It lets a scenario assert that an event raises no toast.

**The pattern.** Add an int field (toasts0) to the scenario's St struct. In the step that sets up the trigger, record the baseline next to the other baselines: `S.toasts0 = GameUI_TestToastCount();`. At the end of the step where the event lands, check: `c.check("no narration toast ...", GameUI_TestToastCount() == S.toasts0)`. Record the baseline as late as possible and check as early as possible: any toast from another system in the window fails the check.

**Examples on staging.** tests/scenarios/creatures_lurker.cpp records in the step that places the player under the lurker and checks "no narration toast for the rattle or the drop" once it has dropped; tests/scenarios/creatures_ooze.cpp records in its spawn step and checks "no narration toast for the corrode". Unit tests use the same record-then-compare shape with EXPECT_EQ (src/space/animals.cpp).
