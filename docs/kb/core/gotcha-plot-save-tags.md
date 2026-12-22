---
id: core.gotcha-plot-save-tags
title: Plot sections are saved under per-section tags; a new per-plot field extends the tag ladder
kind: gotcha
area: core
topics: [saves, plots]
sources: ["src/engine/plots.cpp:PlotSet::save", "src/engine/savemigrate.cpp", "#738", "#745", "#3405", "#3312", "#1771", "#3289"]
paths: [src/engine/plots.cpp, src/engine/savemigrate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9d5cc0dc kb-core-infra-cards-3893c
status: draft
---
`PlotSet::save` (src/engine/plots.cpp) starts the plot text with a header tag that says which sections follow: the tags run "plots".."plots7" (each older tag a prefix of the next), and "plots9" is written instead of "plots7" only when some plot holds micro content (#3405, the micro lines are in src/engine/plotmicro.cpp); "plots8" is skipped because the free objects use it (#3312). `PlotSet::load` accepts a fixed list of tags and returns false on any other: an unknown tag is refused, it does not half-load. A new per-plot field therefore gets a new tag at the end of the ladder, written only when some plot holds the data (the load list extended with it), so saves without the field stay byte-identical (the saves/roundtrip scenario demands byte-equality: save, load, save). It does not need one in practice: the ladder rungs plots9 (#3405), plots10 (#3839 C1e), plots11 (#3726) and plots12-14 (below) all landed with kSaveVersion unchanged - the last bump is #1881's part_palette line, and savemigrate.cpp's kWorldStepTable holds only Step13to14. The ladder is self-describing per section: old saves keep their tag, readers branch on the tag, and migration never rewrites plot sections. Bump kSaveVersion only when a change alters lines outside the ladder's gate - the core.recipe-bump-save-version triggers.

The top of the ladder is chosen by two set-wide flags in `PlotSet::save`: plots12 is written when some plot holds a non-cardinal frame (`anyFrame`, #1771: a "frame ex ey ez nx ny nz" line after the plot header of each such plot), plots13 when some plot holds free decor objects (`anyFree`, #3289, merged: a "free <n>" section per written plot), and plots14 when both are present; otherwise it falls back to plots11 (tint), plots10 (contraptions), plots9 (micro) or plots7. `PlotSet::load` reads plots12/13/14 as plots11 plus the frame section (`isFrameTag`: plots12, plots14) and/or the free-decor section (`isFreeTag`: plots13, plots14), and forces the tint column for every part, as plots11 does. Rotated frames are only made in single player: a joined client skips the rotated frame because NewPlot carries no facing, so the server and clients both make the cardinal frame (#4359, follow-up for a NewPlot facing field in the issue linked from the PR).

The save-side gate and the load-side tag must agree for every plot the save writes: `PlotSet::save` writes the "micro <n>" block only under the set-wide `anyMicro` flag, while `PlotSet::load` decides section presence from the tag alone (`hasMicro = tag == "plots9"`) and, when set, reads "micro <n>" for EVERY written plot. A new tag that implies a section must therefore also force that section for every written plot (emit "micro 0" when a plot holds none); otherwise load's fscanf meets the next section's keyword and the file fails to load. The other sections (fuel, wear, formed, belts) are written unconditionally per plot, so only micro is gated. When adding a plots tag: for every section load reads under it, check the save-side gate that writes it.
