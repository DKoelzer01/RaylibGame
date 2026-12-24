---
id: progression.plot-modes-summary
title: Near, measuring and summary plots (the far-factory summary sim)
kind: subsystem
area: progression
topics: [factory, performance, summary]
sources: [src/engine/factory.cpp:StepOf, src/engine/factory.cpp:UpdateMode, src/engine/factory.cpp:BeginMeasuring, src/engine/factory.cpp:AdvanceSummary, src/engine/factory.cpp:CapOf, src/engine/factory.h:SetNearPoints, "#1261", "#1403", "#1763", "src/engine/factory.cpp:SetNear", "src/engine/factory.cpp:MbStep"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g4
status: reviewed
---
Each plot is in one of three modes:
- **Near** (a player or camera within 1000 m; `Factory::Sync` checks every 0.5 s of sim time and queues each plot's near flag, from
  the camera (`Factory::SetCameraNear`) and the points set with `Factory::SetNearPoints`): stepped every tick with step 1.
- **Measuring** (just left near): stepped once a second with a 20-tick step, staggered by plot index, for
  `kMeasureTicks` (60 s). The sim records each recipe's crafts as caps (`CapOf`).
- **Summary:** not stepped. `AdvanceSummary` runs every `kAdvanceEvery` (10 s) and makes items from the measured rates,
  limited by inputs, output room and the caps.

**Rules.**
- The summary rounds down: it never makes more than the full sim would (unit tests
  `Factory.TheSummaryNeverMakesMoreThanTheFullSimAndNotMuchLess` and `...WithLongCrafts`).
- Far shaft machines run from water wheels, windmills and the steam engines and turbines of a hot boiler with fuel and water (`AdvanceSummary`, `RotationPlot::FreeSourcePermille`, #5975 (far plots: boilers and shafts)). The boiler burns 1 tick of fuel and water a tick while something on its engines' shafts works, takes fuel from its net's chests into an empty fire, cools when dry and warms (burning, giving nothing) when resupplied. Pipes keep filling its tank (main thread, every 0.5 s). A dynamo supplies at most its measured EU (`ecap`) and what its shaft turns. Cranks and large boilers give nothing far. A motor (#6009) turns a shaft with measured machines, at rated speed, and draws `kMotorEuPerTick` for the share of time the busiest of them runs (a short supply turns it slower, and a machine under its minimum speed stands, as near), from generators or a dynamo (batteries give nothing far); a motor on a shaft that also loads a dynamo gives and draws nothing, so no motor to dynamo cycle exists. A far generator burns as near (#6057): its banked EU, then whole ticks of the item it has lit, and a new item only when those run out (with none left, what remains is spread over the advance). A far fuel-fired machine (a furnace) still rounds its fuel up to a whole item per advance. A steam turbine works as an engine does, on the first ordinary boiler of its steam net (#5966).
- A player insert or take on a far plot, or a layout change, restarts measuring (pipe flows into tanks and out of
  pumps do not).
- Leaving near after 30 s or more keeps the caps of the last 30-60 s near; measuring may only raise them (`SetNear`).
- A plot with a formed structure DOES enter summary once measured (#1763 merged): `UpdateMode` has no `hasStructures` early return, and a structure's summary nodes take power through its energy hatches (`Factory.APlotWithAFormedStructureEntersSummaryAfterMeasuring`, `...AFormedStructureSummaryNodeTakesEuThroughItsEnergyHatch`).
- A formed controller's caps come only from the measuring window: `MbStep` counts crafts but never the near buckets (`nearCur` is filled only by `TickPlot`'s single-machine step), and its saved `cap` tokens are rejected on load - a token is kept only if the recipe still belongs to the saved machine type with that first output, and a structure's recipes belong to its `machine`, not to `MbController`; `SetNear` likewise rejects loaded caps for a `hasStructures` plot (#1763).
- The summary sim skips a generator whose `euCap` is 0 (`SumGen`'s guard in `AdvanceSummary`). `euCap` is filled only by measuring: `UpdateMode` sets it to the larger of `nearEuCap` and the measuring window's `euWindow`, and a plot loaded in the summary copies `nearEuCap`. A summary unit test that wants power to scale its recipe sets `euCap` by hand, as the summary-generator test does. The saved `ecap` token loads into `nearEuCap` with no machine check.
- The summary flag and caps are saved (`sum`, `cap`, `ecap` tokens); a plot saved in summary, with no formed structure,
  continues in it when loaded far (`Factory.APlotSavedInTheSummaryGoesOnInItWhenLoadedFar`).

**Why.** Thousands of far machines cost almost nothing, and the player can never gain by walking away.

**Do not** add a machine behaviour that produces items outside recipes without teaching the summary about it: far plots
would stop making it (alchemy has this open as #1402 (far plots' summary sim and distilleries draining by pipe)).
Switch: `progression.switch-factory-summary`.
