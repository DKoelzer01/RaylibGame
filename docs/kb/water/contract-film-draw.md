---
id: water.contract-film-draw
title: Thin films are drawn per cell from FilmMinFill (about 0.5 cm); one 2 cm skin
kind: contract
area: water
topics: [mesh, films]
sources: ["src/engine/waterfield.cpp:FilmMinFill", "src/engine/waterfield.cpp:ChunkSampler", "src/engine/voxel.cpp:MeshChunkWater", "#3420", "PR #3426", "PR #3441", "docs/notes/decisions.md", "src/engine/waterfield.cpp:FilmDrapeOn"]
paths: [src/engine/waterfield.cpp, src/engine/voxel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
A ground-resting cell under 64 fill units (a film) is drawn when it holds at least `WaterField::FilmMinFill()` units,
awake or asleep alike. `FilmMinFill()` = 5 units at the 0.25 m cell (about 0.5 cm; `lround(1.275 / CellSize)`).
User rulings 2026-12-09: 1 cm first (21:05 CST), then 0.5 cm (23:15 CST), in decisions.md "Water: how thin and how far a
film is drawn". Drawing only: simulated cells are unchanged. A drawn film is lifted to at least `kFilmLift` (~5 cm) over
its ground share (the bed is stepped). `MeshChunkWater` uses one 0.02 m skin (`kSkin`) for all simulated water; the old
15 cm skin for sleeping bricks (#360) is gone. `Brick::moving` now only matters for the drawn current. The 150 m fade of
the rulings is not done.

Guards: unit tests `WaterField.FilmRuleIsPerCell`, `MovingFilmLiftOnlyOnGround`; scenarios `fluid/film-view-axis`,
`fluid/film-view-diag`, `water/film-on-tiles`. `fluid/pond-shore` is for captures (it only checks the water stays in its
bowl).

**Drape switch.** `RAYLIBGAME_WATER_FILM_DRAPE` (`WaterField::FilmDrapeOn`, off by default; tests: `FilmDrapeForTest`)
draws a ground film at true thickness, `ck + (sh + f) / 255` cells, with no lift and no `FilmMinFill` cut, and the mesher
skips the `kSkin` cull for simulated water. Off: `ck + (sh + max(f, kFilmLift)) / 255`, not drawn under `FilmMinFill()`.
`sh` = ground share. The mesher reads the eased `Brick::drawn`; `Site::cell` and `CellFill` return the simulated `fill`.
Code: `src/engine/waterfield.cpp:ChunkSampler::openSurface`, `src/engine/voxel.cpp:MeshChunkWater`.
