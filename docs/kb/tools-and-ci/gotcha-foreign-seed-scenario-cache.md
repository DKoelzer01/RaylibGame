---
id: tools-and-ci.gotcha-foreign-seed-scenario-cache
title: A scenario bake goes back to the shared erosion cache only over the same seed, or when none exists
kind: gotcha
area: tools-and-ci
topics: [scenarios, erosion-cache]
sources: [src/space/scenario.cpp:Scenario_Shutdown, src/space/scenario.cpp:OwnBakeEnv, src/engine/erosion.cpp:PlanetErosion::PeekKey, tests/scenarios/world_rivers_diag2875.cpp, "#4787", "#5165"]
paths: [src/space/scenario.cpp, src/engine/erosion.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1c36ae1f kb-tools-batch3
status: draft
---
`Scenario_Shutdown` copies the scratch `world.sav.erosion` to the shared saves dir (`saves/sandbox.sav.erosion` for the Sandbox world, else `saves/bench.sav.erosion`) when no shared file exists, or when the run baked (`ErosionBakeCount() > 0`) and the two files' header seeds do not differ (`PlanetErosion::PeekKey`; an unreadable shared file is replaced). A run that sets `RAYLIBGAME_WIND` or `RAYLIBGAME_EROSION_*` in its scenario env never gives back (`OwnBakeEnv`).

The trap left: with no shared file yet, a scenario with a non-default seed (the warm cache is seed 42) seeds the cache with its own bake, and later planet scenarios bake again and fail under `RAYLIBGAME_BAKE_MUST_HIT=1`. A scenario that cold-bakes on purpose takes the tag `bakes`; `world/rivers-diag2875` also deletes its scratch `.erosion` at the end. Never delete the shared cache itself.

In the log the bake's MISS reason tells the causes apart: `another seed` is a seed mismatch, `another bake key (version or parameters)` a changed bake version or parameters (`src/engine/erosion.cpp`).
