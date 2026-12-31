---
id: water.switch-water-hf-draw
title: "RAYLIBGAME_WATER_HF_DRAW, _HANDOVER and _JOIN: the GPU water height surface (default off)"
kind: switch
area: water
topics: [water-surface, env-switches, gpu]
sources: ["src/engine/fluid.cpp:Fluid::SurfaceDrawOn", "src/engine/fluid.cpp:Fluid::SurfaceBlendOn", "src/engine/waterhf.cpp:WaterHF::JoinRuleOn", "src/engine/waterhf.cpp:SheetCorner", "src/engine/waterhf.cpp:WaterHF::CornerAt", "docs/notes/decisions.md", "resources/water_surface.vs:sheetCorner", "#3449", "#3451", "#3452", "#3453", "#3530", "#3531", "#3561", "src/engine/fluid.cpp:Fluid::SurfaceHandOverOn", "src/engine/world.cpp"]
paths: [src/engine/waterhf.cpp, src/engine/fluid.cpp, resources/water_surface.vs, tests/scenarios/water_height_surface.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
GPU water height surface (#3449), default off; all switches are read once, so set them before launch.
- `RAYLIBGAME_WATER_HF=1`: fills the per-column tile store, draws nothing.
- `+ RAYLIBGAME_WATER_HF_DRAW=1` (`Fluid::SurfaceDrawOn`; does nothing alone): `WaterHF::Draw` draws tiles within 56 m (GUESS), a quad per simple column, before the chunk water.
- `+ RAYLIBGAME_WATER_HF_BLEND=1`: blends between ticks (`Fluid::SurfaceBlend`).
- `+ RAYLIBGAME_WATER_HF_HANDOVER=1`: tiles and chunk water are drawn interleaved, nearest first (`Planetoid::drawTransparent`, `hfMode` in water.fs).
- `RAYLIBGAME_WATER_HF_JOIN=1`: phase 2's corner rule instead of the default `sheetCorner` (C++ twin `SheetCorner`), for A/B; it parts quads on slopes.

Default on is planned after phase 4 and a playtest; films at true thickness are phase 5 (decisions.md). Scenario `water/height-surface` compares drawn vertices with the C++ twin (`WaterHF::CornerAt`).
