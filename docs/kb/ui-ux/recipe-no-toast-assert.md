---
id: ui-ux.recipe-no-toast-assert
title: "Asserting no toast in a scenario: record GameUI_TestToastCount before the event, compare after"
kind: recipe
area: ui-ux
topics: [toasts, scenarios, testing, gameui]
sources: ["src/space/gameui.h:GameUI_TestToastCount", "src/space/gameui.cpp:GameUI_Toast", "tests/scenarios/creatures_lurker.cpp", "tests/scenarios/creatures_ooze.cpp", "#4024"]
paths: [src/space/gameui.h, src/space/gameui.cpp, tests/scenarios/]
confidence: code-verified
verified: 2026-12-13 p2-3893-cards-batch9-triage-writes
status: draft
---
**The hook.** GameUI_TestToastCount() (declared in src/space/gameui.h, defined in src/space/gameui.cpp) returns a process-wide counter that GameUI_Toast increments on every call. It is test-only (#4024) and pinned by the unit test GameUIToastSeam.CountsEveryToast in gameui.cpp. It is the only way a scenario can assert that an event raises no toast.

**The pattern.** Add an int field (toasts0) to the scenario's St struct. In the step that sets up the trigger, record the baseline next to the other baselines: `S.toasts0 = GameUI_TestToastCount();`. At the end of the step where the event lands, check: `c.check("no narration toast ...", GameUI_TestToastCount() == S.toasts0)`. Record the baseline as late as possible and check as early as possible: any toast from another system in the window fails the check.

**Examples on staging.** tests/scenarios/creatures_lurker.cpp records in its setup step and checks "no narration toast for the rattle or the drop"; tests/scenarios/creatures_ooze.cpp checks "no narration toast for the corrode". Unit tests use the same record-then-compare shape with EXPECT_EQ (src/space/animals.cpp, src/space/gameui.cpp).

test_cmd: $TESTS --gtest_brief=1 --gtest_filter=GameUIToastSeam.*
