---
id: core.gotcha-plots-pane-glass
title: The Pane part type and the _glass name rule that yields PatGlass
kind: gotcha
area: core
topics: [plots, parts, patterns]
sources: ["src/engine/plots.cpp:PartType", "src/engine/plots.cpp:PatGlass"]
paths: [src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
plots.cpp defines a `Pane` part type (in the part-name list next to Slab, Panel and Post; `PartType::Pane` serialises as "pane"). Part patterns are inferred from item names, not part types: an item whose name ends in `_glass`, or is exactly `glass`, maps to `PatGlass` in the pattern enum (PatConcrete = 0, PatStone, PatMetal, PatGlass, PatDirt, ... in plots.cpp).

Why it matters: a glass part's look comes from the name-suffix rule, so a Pane item only gets PatGlass when its name ends in _glass.

Do not special-case Pane for glass in new code; extend the name-suffix rule in plots.cpp so every glass-named item matches.
