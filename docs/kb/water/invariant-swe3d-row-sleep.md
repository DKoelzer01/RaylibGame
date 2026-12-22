---
id: water.invariant-swe3d-row-sleep
title: "swe3d row sleep is exact: force-free rows only, radius 2, longer dt recomputes"
kind: invariant
area: water
topics: [swe, swe3d, sleep, determinism]
sources: [src/engine/swe3d.cpp:Cells::substep, src/engine/swe3d.cpp:Cells::passCells, src/engine/swe3d.h:wakeRow]
paths: [src/engine/swe3d.cpp, src/engine/swe3d.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
The state hash must be the same with `Config3::sleep` on and off. A row (j) goes idle only if nothing changed, nothing
crossed a face and no face it owns had a nonzero force; it records `rowIdleDtUs`. A substep computes each row within 2
rows of an awake row or of one whose `rowIdleDtUs` is below the current dt. Every edit, source or external path that
changes a row must `wakeRow` it (a skipped one breaks exactness). Dropping the force test breaks it too: forces scale
with dt. Tests: `Swe3Sleep.ExactAndSkipsQuietRows`, `SweSeam.HashIndependentOfThreads`.
