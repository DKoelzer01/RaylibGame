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
verified: 2026-12-22 9d9b1628 kb-factcheck-water2
status: draft
---
`RAYLIBGAME_FILM_EVAP`, `EnvFlagOr(..., true)`: **on by default** (#3681). On an evaporation substep (about every
20 s), a resting on-ground cell of an awake brick with fill below `filmEvapUnits` loses its whole fill.
`Params::filmEvap = evaporate && filmEvapOn` (fluid.cpp), so `RAYLIBGAME_FLUID_NOEVAP=1` turns it off too.
`filmEvapUnits` is `kFilmEvapDepth` (0.02 m) rescaled by `setCell`: 20 fill units in 0.25 m cells (fluidkernel.h).
For water it reaches films of 10-19 units, which the kernel's #454 thinning (below `minSpread`, a unit a firing)
does not. It does not act in sleeping bricks; their films and puddles thin in the publish dry pass.

The companion switch `RAYLIBGAME_SOAK` (default off): in that dry pass, films (below `minSpread`) resting on soft soil
thin every pass (`DryStep`; silent disables in water.gotcha-fluid-soak-dry). Measured soil drying is about twice rock,
not the 10x guessed in code comments (tests/scenarios/water_soak_dry.cpp); water/shallow-leftovers opts in (#3681).
`WaterField::FilmMinFill` (waterfield.cpp) is a drawing threshold, not an evaporation one: water.contract-film-draw.
