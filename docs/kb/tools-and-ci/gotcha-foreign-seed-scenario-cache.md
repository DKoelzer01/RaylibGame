---
id: tools-and-ci.gotcha-foreign-seed-scenario-cache
title: A foreign-seed scenario bake replaces the shared warm erosion cache on shutdown
kind: gotcha
area: tools-and-ci
topics: [scenarios, erosion-cache]
sources: [src/space/scenario.cpp:Scenario_Shutdown, tests/scenarios/ui_cancel_bake.cpp]
paths: [src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
`Scenario_Shutdown` copies `<runDir>/scratch/world.sav.erosion` to the shared saves dir (`saves/sandbox.sav.erosion` for the Sandbox world, else `saves/bench.sav.erosion`) when the scratch file exists and (no shared file exists or `ErosionBakeCount() > 0`). A scenario whose world has a seed other than the shared cache's warm seed (scenarios default to seed 42) therefore gives back a cache keyed to its own seed. Later scenarios cold-bake and fail under `RAYLIBGAME_BAKE_MUST_HIT=1`.

Mitigation (used by ui_cancel_bake.cpp): delete the scratch copy (`WorldSavePath() + ".erosion"`) at the scenario's end. Never delete the shared cache itself. Detail from proposal #24; the copy condition was re-found on staging, the mitigation line was not re-checked.
