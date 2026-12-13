---
id: core.gotcha-plot-save-tags
title: Plot sections are saved under per-section tags; a new per-plot field extends the tag ladder
kind: gotcha
area: core
topics: [saves, plots]
sources: ["src/engine/plots.cpp:PlotSet::save", "src/engine/savemigrate.cpp", "#738", "#745", "#3405", "#3312"]
paths: [src/engine/plots.cpp, src/engine/savemigrate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9d5cc0dc kb-core-infra-cards-3893c
status: draft
---
`PlotSet::save` (src/engine/plots.cpp) writes each section under its own tag: the base tags run "plots".."plots7", and "plots9" is written when any plot holds micro content (#3405); "plots8" is skipped because free objects live there (#3312). On load, an unknown tag is refused gracefully - the load returns false, it does not half-load. A new per-plot field gets a new tag at the end of the ladder, written only when some plot holds the data, so old-tag saves stay byte-compatible (the saves/roundtrip scenario demands byte-equality). A tag-only addition needs no `kSaveVersion` bump; the world header bumps only for changes outside the tag chain (migration in src/engine/savemigrate.cpp).
