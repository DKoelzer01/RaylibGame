---
id: progression.gotcha-machineview-freshness
title: Chest food freshness reaches the UI through MachineView.inFresh
kind: gotcha
area: progression
topics: [factory, ui, machines, food]
sources: [src/engine/factory.h:MachineView, src/engine/factory.cpp:FillView, src/engine/netproto.cpp, "#3802", "#3906"]
paths: [src/engine/factory.h, src/engine/factory.cpp, src/engine/netproto.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
**State.** `MachineView` (src/engine/factory.h) carries `std::vector<int64_t> inFresh` (#3906): per input slot, the ticks the stack stays fresh (the unit `Inventory::spoil` uses), -1 untracked. `FillView` (src/engine/factory.cpp) fills it beside inSlots/inCenti -- TEST(FactoryView, ChestFreshnessReachesThePublishedView) checks it -- and the machine-view message in src/engine/netproto.cpp serializes it (slot index plus ticks, -1 skipped; round-trip tested). So a UI reads chest freshness from `inFresh` directly; no query and no view extension needed. The older claim that MachineView has no freshness field and the wire struct drops it is stale: it held before the #3906 wire batch landed.

**Freshness lives engine-side:** `Stack::freshLeft` (src/engine/factory.cpp). The chest decay loop (the `Power::Storage` branch of the machine step) lazy-fills a food slot with no age to `Inventory::kTicksPerDay` times its shelf days (the `gFoodShelfDays` hook), then ages it on each `TickPlot` step (3 sim ticks per factory tick, scaled by the `gSpoilRateScale` hook) and turns it into rot at 0. A far plot in Summary mode takes no `TickPlot` step (`StepOf` returns 0) and `AdvanceSummary` does not age food. Saved under the "fr" tag (#3802).
