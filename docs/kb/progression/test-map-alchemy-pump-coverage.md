---
id: progression.test-map-alchemy-pump-coverage
title: "Alchemy pump-type coverage: IsWaterPump test in alchemy.cpp; suite Waterworks in waterworks.cpp"
kind: test-map
area: progression
topics: [alchemy, pumps, tests]
sources: [src/space/alchemy.cpp:Alchemy_Update, src/engine/plots.h:IsWaterPump, src/space/waterworks.cpp:Waterworks_Update, "#3004"]
paths: [src/space/alchemy.cpp, src/space/waterworks.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab6 kb-progression3-g1
status: draft
---
The Alchemy unit tests (the `RAYLIBGAME_UNIT_TESTS` block of `src/space/alchemy.cpp`, suite `Alchemy`) check data,
recipes, items and the pure `Alchemy_PlanRun` over `RunMember`/`RunRole`; none calls `Alchemy_Update`. The run-ends collection in
`Alchemy_Update` and its pump -> `RunRole::WaterPump` fallback are inline and need a Scene with plots, so a PartType-level
bug like #3004 (`RotaryPump` skipped by the ends test) cannot fail a PlanRun test. Pump-type coverage therefore lives at the
PartType level: the shared `IsWaterPump(PartType)` in `src/engine/plots.h` (added for #3004), asserted for WaterPump,
HandPump and RotaryPump in an Alchemy test. `Waterworks_Update` (`src/space/waterworks.cpp`) uses the same helper. That file has
its own unit tests, suite `Waterworks` (among them `PumpReachesItsPipeNetworksOnly` and
`FlowHoldsAcrossThePassesBetweenDeliveries`): use `--gtest_filter=Waterworks.*` for a change there. The rotary pump also
has a scenario, `factory/rotary-pump`.
