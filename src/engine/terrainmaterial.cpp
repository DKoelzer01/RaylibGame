#include "terrainmaterial.h"
#include "utils/logger.h"

#include <fstream>
#include <sstream>

namespace {
// The keys in VoxelMaterial order: the one place the enum meets the data (a new material adds its key here).
const char* const kKeys[] = { "rock", "regolith", "ice", "ore", "sand", "gravel", "grass", "snow", "clay",
                              "granite", "basalt", "sandstone", "limestone", "marble",
                              "pebbles", "silt", "mud", "farmland", "ash", "lava", "mana_field" };
static_assert(sizeof(kKeys) / sizeof(kKeys[0]) == (size_t)VoxelMaterial::Count, "a VoxelMaterial without a key");

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r"), b = s.find_last_not_of(" \t\r");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}
std::vector<std::string> Split(const std::string& s, char c) {
    std::vector<std::string> out;
    std::string cur;
    std::istringstream in(s);
    while (std::getline(in, cur, c)) out.push_back(Trim(cur));
    if (!s.empty() && s.back() == c) out.push_back("");
    return out;
}

const std::vector<TerrainMaterialDef>& Table() {
    static const std::vector<TerrainMaterialDef> table = [] {
        std::vector<TerrainMaterialDef> t;
        std::ifstream f("resources/data/terrain_materials.txt");
        std::stringstream ss;
        ss << f.rdbuf();
        std::string error;
        if (!f || !TerrainMaterial_Parse(ss.str(), t, &error)) {
            // Every material as rock under its own name: the game runs, and says why the ground looks and digs wrong.
            LOG_ERROR("World", "resources/data/terrain_materials.txt: %s\n", f ? error.c_str() : "missing");
            t.assign((size_t)VoxelMaterial::Count, TerrainMaterialDef{});
            for (size_t i = 0; i < t.size(); ++i) t[i].key = kKeys[i];
        }
        return t;
    }();
    return table;
}
}

int TerrainMaterial_FromKey(const std::string& key) {
    for (int i = 0; i < (int)VoxelMaterial::Count; ++i) if (key == kKeys[i]) return i;
    return -1;
}

bool TerrainMaterial_Parse(const std::string& text, std::vector<TerrainMaterialDef>& out, std::string* error) {
    auto fail = [&](int line, const std::string& why) { if (error) *error = "line " + std::to_string(line) + ": " + why; return false; };
    out.assign((size_t)VoxelMaterial::Count, TerrainMaterialDef{});
    std::vector<bool> seen(out.size(), false);
    std::istringstream in(text);
    int n = 0;
    for (std::string line; std::getline(in, line);) {
        ++n;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::vector<std::string> c = Split(line, '|');
        if (c.size() != 8) return fail(n, "want 8 columns (key | dig item | tier | dust | audio | step | lod as | flags)");
        const int id = TerrainMaterial_FromKey(c[0]);
        if (id < 0) return fail(n, "unknown material '" + c[0] + "'");
        if (seen[id]) return fail(n, "'" + c[0] + "' twice");
        seen[id] = true;
        TerrainMaterialDef& d = out[id];
        d.key = c[0];
        std::istringstream items(c[1]);
        if (!(items >> d.soilItem)) return fail(n, "no dig item");
        if (!(items >> d.item)) d.item = d.soilItem;
        if (c[2].empty() || c[2].find_first_not_of("0123456789") != std::string::npos) return fail(n, "tier '" + c[2] + "'");
        d.pickTier = std::stoi(c[2]);
        int r = 0, g = 0, b = 0;
        char sep1 = 0, sep2 = 0;
        std::istringstream rgb(c[3]);
        if (!(rgb >> r >> sep1 >> g >> sep2 >> b) || sep1 != ',' || sep2 != ',' || r < 0 || r > 255 || g < 0 || g > 255 || b < 0 || b > 255)
            return fail(n, "dust '" + c[3] + "' (want r,g,b)");
        d.dust = { (unsigned char)r, (unsigned char)g, (unsigned char)b, 255 };
        d.audio = c[4];
        d.step = c[5];
        d.lodAs = TerrainMaterial_FromKey(c[6]);
        if (d.lodAs < 0 || d.lodAs >= 8) return fail(n, "lod as '" + c[6] + "' (one of the first 8 materials)");
        std::istringstream flags(c[7]);
        for (std::string fl; flags >> fl;) {
            if (fl == "till") d.tillable = true;
            else if (fl == "translucent") d.translucent = true;
            else return fail(n, "flag '" + fl + "'");
        }
    }
    for (size_t i = 0; i < seen.size(); ++i) if (!seen[i]) return fail(n, std::string("no row for '") + kKeys[i] + "'");
    return true;
}

const TerrainMaterialDef& TerrainMaterial_Get(int m) {
    const std::vector<TerrainMaterialDef>& t = Table();
    return t[(m >= 0 && m < (int)t.size()) ? m : 0];
}

const char* VoxelMaterialName(VoxelMaterial m) {
    return (int)m < (int)VoxelMaterial::Count ? TerrainMaterial_Get(m).key.c_str() : "?";
}

bool VoxelMaterialTranslucent(int m) {
    // The mesher asks per edited lattice point: a flat copy of the one flag.
    static const std::vector<bool> flag = [] {
        std::vector<bool> f((size_t)VoxelMaterial::Count);
        for (size_t i = 0; i < f.size(); ++i) f[i] = TerrainMaterial_Get((int)i).translucent;
        return f;
    }();
    return m >= 0 && m < (int)flag.size() && flag[m];
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#2785) The shipped table has a row for every material and keeps what the old switches said.
TEST(TerrainMaterial, ShippedTableLoadsWithARowPerMaterial) {
    std::ifstream f("resources/data/terrain_materials.txt");
    ASSERT_TRUE(f) << "run from the repo root";
    std::stringstream ss;
    ss << f.rdbuf();
    std::vector<TerrainMaterialDef> t;
    std::string error;
    ASSERT_TRUE(TerrainMaterial_Parse(ss.str(), t, &error)) << error;
    for (int i = 0; i < (int)VoxelMaterial::Count; ++i) EXPECT_EQ(t[i].key, kKeys[i]);
    const auto& grass = t[(int)VoxelMaterial::Grass];
    EXPECT_EQ(grass.soilItem, "dirt");
    EXPECT_EQ(grass.item, "regolith");
    EXPECT_TRUE(grass.tillable);
    EXPECT_EQ(grass.pickTier, 0);
    EXPECT_EQ(grass.step, "grass");
    EXPECT_EQ(t[(int)VoxelMaterial::Clay].item, "clay");
    EXPECT_EQ(t[(int)VoxelMaterial::Clay].lodAs, (int)VoxelMaterial::Regolith);
    EXPECT_EQ(t[(int)VoxelMaterial::Basalt].pickTier, 1);
    EXPECT_TRUE(t[(int)VoxelMaterial::ManaField].translucent);
    EXPECT_EQ(t[(int)VoxelMaterial::ManaField].lodAs, (int)VoxelMaterial::Ice);
    for (int i = 0; i < (int)VoxelMaterial::Count; ++i) EXPECT_EQ(t[i].translucent, i == (int)VoxelMaterial::ManaField) << kKeys[i];
    EXPECT_STREQ(VoxelMaterialName(VoxelMaterial::Lava), "lava");
}

TEST(TerrainMaterial, ParseRefusesBadTables) {
    std::vector<TerrainMaterialDef> t;
    std::string error;
    EXPECT_FALSE(TerrainMaterial_Parse("rock | stone | 1 | 1,2,3 | rock | stone | rock |\n", t, &error));
    EXPECT_NE(error.find("no row for 'regolith'"), std::string::npos) << error;
    EXPECT_FALSE(TerrainMaterial_Parse("slime | goo | 0 | 1,2,3 | soil | dirt | rock |\n", t, &error));
    EXPECT_NE(error.find("unknown material"), std::string::npos) << error;
    EXPECT_FALSE(TerrainMaterial_Parse("rock | stone | 1 | 1,2,3 | rock | stone | lava |\n", t, &error));
    EXPECT_NE(error.find("lod as"), std::string::npos) << error;
    EXPECT_FALSE(TerrainMaterial_Parse("rock | stone | 1 | 1,2 | rock | stone | rock |\n", t, &error));
    EXPECT_NE(error.find("dust"), std::string::npos) << error;
    EXPECT_FALSE(TerrainMaterial_Parse("rock | stone | 1 | 1,2,3 | rock | stone | rock | sparkly\n", t, &error));
    EXPECT_NE(error.find("flag"), std::string::npos) << error;
}
#endif
