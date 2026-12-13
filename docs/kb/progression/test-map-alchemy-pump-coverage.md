---
id: progression.test-map-alchemy-pump-coverage
title: Alchemy pump-type coverage: IsWaterPump test in alchemy.cpp; waterworks.cpp has no unit tests
kind: test-map
area: progression
topics: [alchemy, pumps, tests]
sources: [src/space/alchemy.cpp:Alchemy_Update, src/engine/plots.h:IsWaterPump, src/space/waterworks.cpp:Waterworks_Update, "#3004"]
paths: [src/space/alchemy.cpp, src/space/waterworks.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
The Alchemy unit tests (the `RAYLIBGAME_UNIT_TESTS` block of `src/space/alchemy.cpp`, suite `Alchemy`) are mostly pure
`Alchemy_PlanRun` tests over `RunMember`/`RunRole`; `PartType` does not appear in them. The run-ends collection in
`Alchemy_Update` and its pump -> `RunRole::WaterPump` fallback are inline and need a Scene with plots, so a PartType-level
bug like #3004 (`RotaryPump` skipped by the ends test) cannot fail a PlanRun test. Pump-type coverage therefore lives at the
PartType level: the shared `IsWaterPump(PartType)` in `src/engine/plots.h` (added for #3004), asserted for WaterPump,
HandPump and RotaryPump in an Alchemy test. `Waterworks_Update` (`src/space/waterworks.cpp`) uses the same helper and the
file has NO unit-test block: pump handling there is covered only by scenarios (`tests/scenarios/factory_rotary_pump.cpp`,
`tests/scenarios/magic_alchemy.cpp`). A wiring-only change there has no unit test to run: use a build plus an adjacent
filter as the test_cmd.
