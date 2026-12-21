---
id: progression.recipe-factory-stats-scenario
title: Recipe: run a sustained-rate factory line headless and assert on its stats
kind: recipe
area: progression
topics: [factory, tests, scenarios, statistics]
sources: [tests/scenarios/factory_stats.cpp, src/engine/factory.h:SetSpeed, src/engine/factory.h:MachineView, src/engine/factory.h:StatLine]
paths: [tests/scenarios/factory_stats.cpp, src/engine/factory.h, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 b992aa01 p2-3893-batch3
status: draft
---
**Recipe - a sustained-rate factory line, headless.** Pattern: tests/scenarios/factory_stats.cpp.
1. Keep `terrainTool.creative = true` (else the research gate locks the recipes), build the line on a plot with `BuildTool_Place` (there: generator, cable, macerator), then `Factory::Sync` and a few `WaitTicks`.
2. `Factory::SetSpeed(N)` (src/engine/factory.h: "tests: run the 20 Hz clock this many times faster") ties factory time to the sim clock x N; end with `Factory::SetSpeed(1)`.
3. Seed the inputs once with `Factory::Insert` / `Factory::InsertFuel` (line, machine, item, count); read machine state from `Factory::View`'s `MachineView` (`inSlots`, `fuelSlot` - src/engine/factory.h).
4. Wait on stats, not wall time: poll `Factory::StatsView` for the line's output item's `StatLine.made >= target`.
5. Collect with `Factory::Extract`.

**Timing floor.** Stat buckets roll per factory second, so to assert over M minutes of production wait until `coveredMinutes >= M` (factory_stats.cpp turns coveredMinutes into factory ticks, `coveredMinutes * 60 * kTicksPerSecond`, for its EU totals); a higher SetSpeed reaches the floor in less sim time.
