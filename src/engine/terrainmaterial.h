#pragma once
// (#2785) The terrain materials' data: one row per VoxelMaterial in resources/data/terrain_materials.txt (name, dig item,
// pick tier, dust colour, audio and footstep class, far-LOD stand-in, till and translucent flags), read once. Code asks
// here instead of switching on the id, so a new material is one enum value, one key and one data row.
#include "voxel.h"
#include <raylib.h>
#include <string>
#include <vector>

struct TerrainMaterialDef {
    std::string key;                       // "rock": VoxelMaterialName
    std::string item = "stone";            // what a stroke yields
    std::string soilItem = "stone";        // ...on a planet with soil
    int pickTier = 1;                      // 0: soft (a shovel digs it)
    Color dust = { 128, 126, 124, 255 };
    std::string audio = "rock";            // AudioMat by name
    std::string step = "stone";            // StepSurface by name
    int lodAs = 0;                         // the legacy weight (0-7) it draws as
    bool tillable = false, translucent = false;
    // Its look on the planet palette (`look` rows; lighting.fs): texture layer, roughness, detail-normal strength, extra
    // specular; the layer's colour times `mul`, then `over` (rgb, amount) mixed over it; `glow` emitted; `rock`: buried
    // rock's tone patches apply.
    int layer = 6;
    float rough = 0.75f, bump = 1.0f, shiny = 0.0f;
    Vector3 mul = { 1, 1, 1 }, glow = { 0, 0, 0 };
    Vector4 over = { 0, 0, 0, 0 };
    bool rock = false;
};

// The looks for lighting.fs, VoxelMaterial::Count entries each: surface (layer, rough, bump, shiny), mul (rgb), over
// (rgba), glow (rgb, w = rock flag). Arrays of kTerrainMaterialsMax entries; returns the count filled.
constexpr int kTerrainMaterialsMax = 32; // lighting.fs kMatMax
int TerrainMaterial_ShaderTable(float* surface4, float* mul3, float* over4, float* glow4);

// The row of material `m` (an id out of range: rock's).
const TerrainMaterialDef& TerrainMaterial_Get(int m);
inline const TerrainMaterialDef& TerrainMaterial_Get(VoxelMaterial m) { return TerrainMaterial_Get((int)m); }
// Parses a table's text into one row per VoxelMaterial (rows found by key; out sized VoxelMaterial::Count). False, with
// the first problem in `error`, on a malformed row, an unknown or repeated key, or a key with no row.
bool TerrainMaterial_Parse(const std::string& text, std::vector<TerrainMaterialDef>& out, std::string* error);
// The id of a key ("mana_field"), -1 if none.
int TerrainMaterial_FromKey(const std::string& key);
