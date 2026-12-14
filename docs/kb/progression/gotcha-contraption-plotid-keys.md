---
id: progression.gotcha-contraption-plotid-keys
title: The contraption registry key is (netId, plotId, anchor): plot ids repeat across planetoids, so every lookup must match all three
kind: gotcha
area: progression
topics: [contraption, plots, registry]
sources: ["src/engine/contraption.cpp:Contraption_Disassemble", "src/engine/contraption.cpp:Contraption_Update", "src/engine/contraption.cpp:OwnedBy", "src/engine/contraption.h:Contraption", "#3839"]
paths: [src/engine/contraption.cpp, src/engine/contraption.h]
confidence: code-verified
supersedes: []
verified: 2026-12-14 a21b7d48 kb-progression-contract-cards-3893j
status: draft
---
**Symptom.** A new contraption lookup or gesture matches only plotId and anchor and steps or disassembles another body's contraption. The `Contraption_Disassemble` comment in src/engine/contraption.h still says "the same plotId and anchor"; the code matches netId too.

**Cause.** Plot ids are per-PlotSet counters: each planetoid numbers its plots from its own counter, so two loaded bodies share plot ids (#3839 C1e). Every registry entry now carries the owning body's `Planetoid::netId`: `Contraption_Assemble` takes it, `Contraption_Disassemble` and `Contraption_Update` match it, and the `contraption` save line starts with it (test `SamePlotIdOnTwoBodiesDoesNotCollide`).

**What to do.** Match all three: netId, plotId, anchor. netId is 0 until assigned; `OwnedBy` then falls back to plot-id-in-set matching, so `Contraption_CountFor` / `Contraption_SaveFor` conflate bodies that share a plot id on a body without a netId.
