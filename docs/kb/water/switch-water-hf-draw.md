---
id: water.switch-water-hf-draw
title: RAYLIBGAME_WATER_HF_DRAW and RAYLIBGAME_WATER_HF_JOIN: the GPU water height surface (default off)
kind: switch
area: water
topics: [water-surface, env-switches, gpu]
sources: ["src/engine/fluid.cpp:Fluid::SurfaceDrawOn", "src/engine/fluid.cpp:Fluid::SurfaceBlendOn", "src/engine/waterhf.cpp:WaterHF::JoinRuleOn", "src/engine/waterhf.cpp:SheetCorner", "src/engine/waterhf.cpp:kHandOver", "resources/water_surface.vs:sheetCorner", "#3449", "#3451", "#3452", "#3453", "#3530", "#3531", "#3561"]
paths: [src/engine/waterhf.cpp, src/engine/fluid.cpp, resources/water_surface.vs, tests/scenarios/water_height_surface.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
GPU water surface (design #3449). `RAYLIBGAME_WATER_HF=1` fills the per-column tile store and draws nothing. `RAYLIBGAME_WATER_HF_DRAW=1` as well makes `WaterHF::Draw` (waterhf.cpp,
called from `Planetoid::drawTransparent` before the chunk water) draw every fluid tile within about 56 m (GUESS) as 256 quads, one per simple column, from those records;
`Fluid::SurfaceDrawOn()` = TilesOn() && the DRAW flag. DRAW alone does nothing. Both are read once (static): set them before launch. Default on is planned only after phase 4
and a playtest (decisions.md). Done since: tick blending (phase 3, #3452: `Fluid::SurfaceBlendOn()` in fluid.cpp, static `SurfaceDrawOn()` && `RAYLIBGAME_WATER_HF_BLEND=1`; blend alpha in `Fluid::SurfaceBlend()`) and the phase 4 hand-over (#3453: `kHandOver = 0.25` in waterhf.cpp, `hfMode` in water.fs). Not yet: films drawn by the surface (phase 5); the marched chunk mesh still draws everything beneath it.

Corner rule for a corner shared by up to four columns: the default is the sheet rule (`sheetCorner` in water_surface.vs, C++ twin `SheetCorner`): one height per corner
independent of which column asks, so quads cannot part: mean of the simple surfaces on a slope or pool; on a real drop (lower surface 1-2 cells under the higher bed, GUESS) the lip
height with a one-cell ramp on the lower quad; a dry column taper under 6-12 cm (GUESS). `RAYLIBGAME_WATER_HF_JOIN=1` (`WaterHF::JoinRuleOn()`) restores phase 2's join rule
(fits pools only; on slopes it draws stacked terraces with gaps): use it for an A/B. Scenario water/height-surface reads the drawn vertices back and compares with SheetCorner.
Open: stray plates and pale quads remain in captures (#3531).
