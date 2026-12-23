---
id: progression.invariant-summary-never-more
title: The summary sim never makes more than the full sim
kind: invariant
area: progression
topics: [factory, summary, performance]
sources: [src/engine/factory.cpp:AdvanceSummary, src/engine/factory.cpp:CapOf, "#1261", "#1403"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 coordinator-15
status: reviewed
---
A far plot in Summary mode makes at most what the same plot would make stepped tick by tick, and not much less. It
rounds down, and each machine's recipe is capped at its crafts per 60 s: the higher of the measuring window's and, after 30 s or
more near, the last 30-60 s near (`CapOf`, `SetNear`, `UpdateMode`; saved as `cap`, a generator's EU cap as `ecap`).

**Guards:** `Factory.TheSummaryNeverMakesMoreThanTheFullSimAndNotMuchLess`,
`Factory.TheSummaryNeverMakesMoreThanTheFullSimWithLongCrafts`, `Factory.LeavingNearAtAnyTimeKeepsTheNearCaps`,
`Factory.AFarPlotMeasuresThenEntersSummaryWithItsCaps`; scenario `factory/summary-ingame` (away output at most the near
rate plus two crafts, at least 80% of it; `tests/scenarios/factory_summary.cpp`).

**History:** #1403 (summary sim makes more than the full sim with long crafts on a power-limited line): one craft more
per machine; fixed with the caps.

**If broken:** walking away from a factory becomes the best way to produce (an exploit), and the oracle tests fail.

**Do not** round a rate up, or let a new machine feature (a new power kind, fluid outputs) run in summary without an
oracle test against the full sim.
