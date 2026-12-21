---
id: water.switch-film-evap
title: "RAYLIBGAME_FILM_EVAP: thin resting films under 2 cm evaporate whole; on by default"
kind: switch
area: water
topics: [fluids, env, films]
sources: ["src/engine/fluid.cpp:filmEvapOn", "src/engine/fluidkernel.h:FluidKernel::Params", "src/engine/fluidkernel.cpp", "src/engine/fluid.cpp:DryStep", "tests/scenarios/water_soak_dry.cpp", "#3681", "#454", "#1944"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp, src/engine/fluidkernel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1701
status: draft
---
`RAYLIBGAME_FILM_EVAP`, `EnvFlagOr(..., true)`: **on by default** (#3681). A resting on-ground cell with fill
below `filmEvapUnits` loses its whole fill to evaporation; `Params::filmEvap = evaporate && filmEvapOn` is set
where fluid.cpp prepares kernel params. `filmEvapUnits` is `kFilmEvapDepth` (0.02 m) rescaled by `setCell` - 20
fill units in 0.25 m cells (fluidkernel.h). Gates: the column and face rules in fluidkernel.cpp (fill > 0, below
depth, `onGround`). It reaches films beyond `minSpread` (10-19 units) that the old #454 band (below minSpread,
one unit per pass) does not touch, and zeroes whole films below depth at once.

The companion switch `RAYLIBGAME_SOAK` (default off) thins films resting on soft soil every dry pass (`DryStep`
in fluid.cpp; silent disables in water.gotcha-fluid-soak-dry). Measured soil drying is about twice rock, not the
10x guessed in code comments (tests/scenarios/water_soak_dry.cpp); water/shallow-leftovers opts in (#3895).
`WaterField::FilmMinFill` (waterfield.cpp) is the drawing threshold only - see water.contract-film-draw.
