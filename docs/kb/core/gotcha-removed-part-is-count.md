---
id: core.gotcha-removed-part-is-count
title: A removed part stays in Plot::parts with type PartType::Count: skip it, never erase it
kind: gotcha
area: core
areas: [core, progression, ui-ux]
topics: [parts, plots, indices]
sources: [src/engine/plots.cpp:Plot::remove, src/engine/plots.h:PartType, src/engine/netid.h:PartRef, src/engine/plots.h:PartPalette_Map]
paths: [src/engine/plots.cpp, src/engine/plots.h, src/engine/netid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: code crashes or acts on a part that is not there (a machine model, a sound, a refund for nothing); or part
indices shift and a client, a save or a conveyor points at the wrong part.

Cause: `Plot::remove(idx)` does not erase the element. It clears the part's cells and sets
`parts[idx].type = PartType::Count`. The slot stays so every other index keeps its meaning: a part is named by
(plot, part index) on the network and in saves (`PartRef`, netid.h).

`PartType::Count` therefore has three meanings: the number of types, "removed part", and "no such type" (what
`PartFromSaveName` and `PartPalette_Map` return for an unknown name or number).

What to do:
- Every loop over `plot.parts` starts with `if (p.type == PartType::Count) continue;`.
- Check an index with `idx < parts.size() && parts[idx].type != PartType::Count` before using it.
- Never `erase` from `parts` or reorder it.
