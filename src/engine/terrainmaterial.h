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
};

// The row of material `m` (an id out of range: rock's).
const TerrainMaterialDef& TerrainMaterial_Get(int m);
inline const TerrainMaterialDef& TerrainMaterial_Get(VoxelMaterial m) { return TerrainMaterial_Get((int)m); }
// Parses a table's text into one row per VoxelMaterial (rows found by key; out sized VoxelMaterial::Count). False, with
// the first problem in `error`, on a malformed row, an unknown or repeated key, or a key with no row.
bool TerrainMaterial_Parse(const std::string& text, std::vector<TerrainMaterialDef>& out, std::string* error);
// The id of a key ("mana_field"), -1 if none.
int TerrainMaterial_FromKey(const std::string& key);
