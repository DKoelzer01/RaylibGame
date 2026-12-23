---
id: lighting.graphics-quality-knobs
title: "Graphics quality: what settings scale and what is env or CLI only"
kind: subsystem
area: lighting
topics: [settings, performance, rendering]
sources: [src/engine/scenery.h:SceneryOptions, src/space/menus.h:GameSettings, src/space/menus.cpp:Settings_ApplyGraphics, src/space/menus.cpp:Settings_FillMin, src/engine/scene.cpp:Scene_SetShadowQuality, "#5712", "#5604", "#5170", "#4888"]
paths: [src/engine/scenery.h, src/space/menus.h, src/space/menus.cpp, src/engine/scene.cpp, src/engine/scenetarget.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
The quality options in `GameSettings` are applied in `Settings_ApplyGraphics` (VSync, FPS cap and FOV in `Settings_Apply`); it does not pick values by GPU. Terrain detail Low also forces anti-aliasing off.

**Scaled by a setting.**
- `terrainDetail`: LOD factor; Low also shrinks the preload ring and turns anti-aliasing off; Low and Medium use cheap far shading.
- `shadowQuality`: -1 (Minimal) draws no sun shadow maps (the shaders gate the sun by sky flags baked at meshing; the first switch to it remeshes, `gSunShutRefresh`); 0 drops the wide cascade; 1 and 2 are the same. `RAYLIBGAME_SHADOW_QUALITY` overrides, `RAYLIBGAME_SHADOWS_MINIMAL` 1 / 0 forces Minimal on / off.
- `ssao`, `contactShadows`, `bloom` (`SceneTarget_SetPostEffects`), `treeNear` (100-400 m full tree meshes), `terrainAniso` (1-8). The env switches `RAYLIBGAME_SSAO`, `_CONTACT_SHADOWS`, `_BLOOM`, `_TREE_NEAR`, `_TERRAIN_ANISO` win.
- `treeWind`, `treeDetail`, `waterReflections`, `physicalSky` (#5712, looks only, `engine/scenery.h`): tree sway (trees only; grass, windmills and the terrain bake keep the wind); far-forest boost, leaf and bark textures, per-tree variation and foliage occlusion; water screen-space reflections; the physical sky and haze. `RAYLIBGAME_TREE_WIND`, `_FAR_FOREST`, `_FOLIAGE_TEX`, `_TREE_VARIATION`, `_FOLIAGE_AO`, `_WATER_SSR`, `_SKY_PHYS`, when set, win.
- `antiAliasing`, `renderScale` (50-100 %), `tonemap`, `brightness`.
- `foliage`: grass only (`grassEnabled`). Trees, bushes and stones are harvestable and always drawn; `--no-foliage` is a bench flag.

**Minimum preset (#5170).** `RAYLIBGAME_SETTINGS=min` lays `Settings_FillMin` over a copy of the settings (never saved). A new quality knob joins it and `Settings_ApplyGraphics` (#4888).

**Not a setting** (env, CLI or constant): bloom levels, SSAO strength and radius, tree and grass draw distance (`--tree-dist`, `--grass-dist`), shadow map size 2048, cascade half-widths (near 32 m, far 200 m, wide 2000 m).
