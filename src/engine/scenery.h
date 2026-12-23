#pragma once
#include "envflag.h"

// (#5712) Looks-only effects the minimum preset turns off, set by Settings_ApplyGraphics. Each one's environment switch,
// when set, wins over the setting.
struct SceneryOptions { bool treeWind = true, treeDetail = true, waterReflections = true, physicalSky = true; };
inline SceneryOptions gScenery;

// Trees only and drawing only: grass, windmills and the terrain bake's RAYLIBGAME_WIND are untouched.
inline bool Scenery_TreeWind() { return EnvFlagOr("RAYLIBGAME_TREE_WIND", gScenery.treeWind); }
inline bool Scenery_FarForest() { return EnvFlagOr("RAYLIBGAME_FAR_FOREST", gScenery.treeDetail); }
inline bool Scenery_FoliageTex() { return EnvFlagOr("RAYLIBGAME_FOLIAGE_TEX", gScenery.treeDetail); }
inline bool Scenery_TreeVariation() { return EnvFlagOr("RAYLIBGAME_TREE_VARIATION", gScenery.treeDetail); }
inline bool Scenery_FoliageAo() { return EnvFlagOr("RAYLIBGAME_FOLIAGE_AO", gScenery.treeDetail); }
inline bool Scenery_WaterReflections() { return EnvFlagOr("RAYLIBGAME_WATER_SSR", gScenery.waterReflections); }
inline bool Scenery_PhysicalSky() { return EnvFlagOr("RAYLIBGAME_SKY_PHYS", gScenery.physicalSky); }
