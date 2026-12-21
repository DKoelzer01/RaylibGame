---
id: progression.recipe-summary-sim-test
title: Testing AdvanceSummary deterministically: Summary mode, a big euCap, and the integer truncation that makes cap 8 yield 7 crafts
kind: recipe
area: progression
topics: [tests, factory, summary, determinism]
sources: [src/engine/factory.cpp:AdvanceSummary, "#539", "#540"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**Goal:** a deterministic unit test of `AdvanceSummary` (`src/engine/factory.cpp`), the fixed-point pass that advances a plot while it is not simulated tick by tick.

**Setup.** Build a `PlotSim` and set `mode = PlotSim::Mode::Summary`, `modeSince = 0`, `lastAdvance = 0`; give the machine `capPerWindow[(int)recipe] = N` and a generator with a large `euCap` (e.g. 100000); call `AdvanceSummary(ps, 0, kCapTicks)` with `kCapTicks = 1200`. The real Measuring phase is nondeterministic: `euWindow` accumulates only delivered power and the power scaling yields 3 or 4 crafts. A big `euCap` makes supply never the limit: `SumGen.scale` defaults to kFix (1000000) and supply is `euCap * kFix / kCapTicks`; keep demand under supply and pass an unsplit `dt`.

**Truncation, the trap.** A SumNode's rate is `min(cap * kFix / kCapTicks, kFix / max(1, TicksOf(m, r)))` crafts per tick times kFix, integer-truncated (`src/engine/factory.cpp`). With cap 8: `8 * 1000000 / 1200 = 6666`, then `6666 * 1200 / 1000000 = 7.9992`, so exactly 7 crafts run; asserting 8 fails on truncation. Assert the truncated number, or choose a cap whose division is exact.
