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
`PlotSet::save` (src/engine/plots.cpp) starts the plot text with a header tag that says which sections follow: the tags run "plots".."plots7" (each older tag a prefix of the next), and "plots9" is written instead of "plots7" only when some plot holds micro content (#3405, the micro lines are in src/engine/plotmicro.cpp); "plots8" is skipped because the free objects use it (#3312). `PlotSet::load` accepts a fixed list of tags and returns false on any other: an unknown tag is refused, it does not half-load. A new per-plot field therefore gets a new tag at the end of the ladder, written only when some plot holds the data (the load list extended with it), so saves without the field stay byte-identical (the saves/roundtrip scenario demands byte-equality: save, load, save). Whether such a tag-only addition also needs a `kSaveVersion` bump is a migration question: see core.recipe-bump-save-version and src/engine/savemigrate.cpp.
