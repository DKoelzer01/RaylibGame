---
id: space.recipe-ptact-unit-tests
title: "Unit-testing PtAct playtester verbs without GL or a running world"
kind: recipe
area: space
topics: [playtester, testing]
sources: ["src/space/ptaction.cpp:PtAct_Step", "src/space/ptaction.cpp:PtAct_Begin", "tests/unit/unit_helpers.h", "#4182"]
paths: [src/space/ptaction.cpp, tests/unit/unit_helpers.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
In the `RAYLIBGAME_UNIT_TESTS` block of src/space/ptaction.cpp (example `TEST(PtAct, GotoAndGatherWithNoTrees)`):
1. Stack-construct `Planetoid body("unit", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 42u, 60000.0f);` (trees stays null).
2. `PtAct_SetHome(&body, -1, DVec3{0,0,0});`, build the action with `PtParse_Action`, then `PtAct_Begin(act)`, which resets
   the action state.
3. `Scene& s = UnitTest::FieldOnlyScene();` is zero-filled storage: only for verbs that never touch GL, Scene strings or
   containers.
4. `PtResult out; PtAct_Step(s, out);`. The first frame skips `GameFrameTime()`, so a verb that answers at once (none_near,
   not_near) needs nothing else.
5. End with `PtAct_SetHome(nullptr, -1, DVec3{0,0,0});` so no later test sees a dangling body.
