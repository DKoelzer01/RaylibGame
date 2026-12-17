---
id: water.contract-film-draw
title: Thin films are drawn per cell from FilmMinFill (about 0.5 cm); no skin cull (#4186)
kind: contract
area: water
topics: [mesh, films]
sources: ["src/engine/waterfield.cpp:FilmMinFill", "src/engine/waterfield.cpp:ChunkSampler", "src/engine/voxel.cpp:MeshChunkWater", "#3420", "PR #3426", "PR #3441", "#4186", "docs/notes/decisions.md"]
paths: [src/engine/waterfield.cpp, src/engine/voxel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
A ground-resting cell under 64 fill units (a film) is drawn when it holds at least `WaterField::FilmMinFill()` units and
not below, awake or asleep alike. `FilmMinFill()` = 5 units at the 0.25 m cell (about 0.5 cm; `lround(1.275 / CellSize)`).
User rulings 2026-12-09: 1 cm first (21:05 CST), then 0.5 cm (23:15 CST), in decisions.md "Water: how thin and how far a
film is drawn". Drawing only: simulated cells are unchanged. A drawn film is lifted to at least `kFilmLift` (~5 cm) over
its ground (the bed is stepped; a stopgap until films are draped on the terrain). `MeshChunkWater` applies no skin cull:
the 15 cm skin for sleeping bricks (#360) became a 2 cm skin (#3420), and that skin itself is gone (user ruling
2026-12-13, #4186) - thin sheets within 2 cm of the ground are drawn. `Brick::moving` now only matters for the
drawn current. Pins: `WaterField.FilmRuleIsPerCell`, `MovingFilmLiftOnlyOnGround`; scenarios `fluid/film-view-axis`,
`film-view-diag`, `fluid/pond-shore`, `water/film-on-tiles`. Known: films nearly absent beyond 30-45 m (#2759); the 150 m
fade is not done. Film scenarios were not repeatable until #3440 (see water.switch-fluid-lockstep), so compare ranges.
