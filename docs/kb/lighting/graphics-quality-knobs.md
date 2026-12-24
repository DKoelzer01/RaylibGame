---
id: lighting.graphics-quality-knobs
title: "Graphics quality: what settings scale and what is env or CLI only"
kind: subsystem
area: lighting
topics: [settings, performance, rendering]
sources: [src/space/menus.h:GameSettings, src/space/menus.cpp:Settings_ApplyGraphics, src/space/menus.cpp:Settings_FillMin, src/engine/scene.cpp:Scene_SetShadowQuality, "#5604", "#5170", "#4888"]
paths: [src/space/menus.h, src/space/menus.cpp, src/engine/scene.cpp, src/engine/scenetarget.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
Env knobs, in no menu row (#4888, `src/engine/presetknobs.h`): `RAYLIBGAME_SHADOW_MAP` (256-4096, default 2048), `RAYLIBGAME_TREE_DIST` (100-10000 m), `RAYLIBGAME_GRASS_DIST` (10-200 m).

The quality options in `GameSettings` are applied in `Settings_ApplyGraphics` (VSync, FPS cap and FOV in `Settings_Apply`); it does not pick values by GPU. Terrain detail Low also forces anti-aliasing off.

**Scaled by a setting.**
- `terrainDetail`: LOD factor; Low also shrinks the preload ring and turns anti-aliasing off; Low and Medium use cheap far shading.
- `shadowQuality`: -1 (Minimal) draws no sun shadow maps (the shaders gate the sun by sky flags baked at meshing; the first switch to it remeshes, `gSunShutRefresh`); 0 drops the wide cascade; 1 and 2 are the same. `RAYLIBGAME_SHADOW_QUALITY` overrides, `RAYLIBGAME_SHADOWS_MINIMAL` 1 / 0 forces Minimal on / off.
- `ssao`, `contactShadows`, `bloom` (`SceneTarget_SetPostEffects`), `treeNear` (100-400 m full tree meshes), `terrainAniso` (1-8). The env switches `RAYLIBGAME_SSAO`, `_CONTACT_SHADOWS`, `_BLOOM`, `_TREE_NEAR`, `_TERRAIN_ANISO` win.
- `antiAliasing`, `renderScale` (50-100 %), `tonemap`, `brightness`.
- `foliage`: grass only (`grassEnabled`). Trees, bushes and stones are harvestable and always drawn; `--no-foliage` is a bench flag.

**Minimum preset (#5170).** `RAYLIBGAME_SETTINGS=min` lays `Settings_FillMin` over a copy of the settings (never saved). A new quality knob joins it and `Settings_ApplyGraphics` (#4888).

**Low preset (#4888).** `RAYLIBGAME_SETTINGS=low`, env only, no menu row: shadow map 1024, trees 800 m, grass 60 m (defaults swapped in `presetknobs.cpp`; their env variables and `--tree-dist` / `--grass-dist` win) and bloom off (`Settings_FillLow`; `RAYLIBGAME_BLOOM` wins). Everything else is the player's setting; benches and scenarios (no settings.txt) get only these four changes (`Settings_ApplyEnvPreset`). SSAO, contact shadows and anisotropy stay out: none is measured alone. Unlike Minimum, Low shortens the tree draw distance (Minimum keeps 2000 m; open with the Planner).

**Not a setting** (env, CLI or constant): bloom levels, SSAO strength and radius, tree and grass draw distance (`--tree-dist`, `--grass-dist`), shadow map size 2048, cascade half-widths (near 32 m, far 200 m, wide 2000 m).
