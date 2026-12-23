#include "terrainmaterial.h"
#include "utils/logger.h"

#include <fstream>
#include <sstream>

namespace {
// The keys in VoxelMaterial order: the one place the enum meets the data (a new material adds its key here).
const char* const kKeys[] = { "rock", "regolith", "ice", "ore", "sand", "gravel", "grass", "snow", "clay",
                              "granite", "basalt", "sandstone", "limestone", "marble",
                              "pebbles", "silt", "mud", "farmland", "ash", "lava", "mana_field", "mycelium", "sulfur_crust", "salt_crust", "nitre_crust", "shale" };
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
    std::vector<bool> seen(out.size(), false), looked(out.size(), false);
    std::istringstream in(text);
    int n = 0;
    // "a,b,c": exactly `count` numbers
    auto numbers = [](const std::string& s, float* v, int count) {
        const std::vector<std::string> p = Split(s, ',');
        if ((int)p.size() != count) return false;
        for (int k = 0; k < count; ++k) {
            char* end = nullptr;
            v[k] = strtof(p[k].c_str(), &end);
            if (p[k].empty() || *end) return false;
        }
        return true;
    };
    for (std::string line; std::getline(in, line);) {
        ++n;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::vector<std::string> c = Split(line, '|');
        if (line.compare(0, 5, "look ") == 0) {
            if (c.size() != 9) return fail(n, "want 9 columns (look key | layer | rough | bump | shiny | mul | over | glow | flags)");
            const std::string key = Trim(c[0].substr(5));
            const int id = TerrainMaterial_FromKey(key);
            if (id < 0) return fail(n, "unknown material '" + key + "'");
            if (looked[id]) return fail(n, "look '" + key + "' twice");
            looked[id] = true;
            TerrainMaterialDef& d = out[id];
            float s[4], mul[3], over[4], glow[3];
            if (!numbers(c[1], &s[0], 1) || !numbers(c[2], &s[1], 1) || !numbers(c[3], &s[2], 1) || !numbers(c[4], &s[3], 1) || s[0] < 0 || s[0] != floorf(s[0]))
                return fail(n, "layer, rough, bump, shiny");
            if (!numbers(c[5], mul, 3) || !numbers(c[6], over, 4) || !numbers(c[7], glow, 3)) return fail(n, "mul (r,g,b), over (r,g,b,a), glow (r,g,b)");
            d.layer = (int)s[0]; d.rough = s[1]; d.bump = s[2]; d.shiny = s[3];
            d.mul = { mul[0], mul[1], mul[2] }; d.over = { over[0], over[1], over[2], over[3] }; d.glow = { glow[0], glow[1], glow[2] };
            std::istringstream flags(c[8]);
            for (std::string fl; flags >> fl;) {
                if (fl == "rock") d.rock = true;
                else return fail(n, "look flag '" + fl + "'");
            }
            continue;
        }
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
    for (size_t i = 0; i < looked.size(); ++i) if (!looked[i]) return fail(n, std::string("no look for '") + kKeys[i] + "'");
    return true;
}

int TerrainMaterial_ShaderTable(float* surface4, float* mul3, float* over4, float* glow4) {
    static_assert((int)VoxelMaterial::Count <= kTerrainMaterialsMax, "lighting.fs kMatMax: more materials than its arrays");
    const int count = (int)VoxelMaterial::Count;
    for (int i = 0; i < count; ++i) {
        const TerrainMaterialDef& d = TerrainMaterial_Get(i);
        const float s[4] = { (float)d.layer, d.rough, d.bump, d.shiny }, m[3] = { d.mul.x, d.mul.y, d.mul.z };
        const float o[4] = { d.over.x, d.over.y, d.over.z, d.over.w }, g[4] = { d.glow.x, d.glow.y, d.glow.z, d.rock ? 1.0f : 0.0f };
        for (int k = 0; k < 4; ++k) { surface4[i * 4 + k] = s[k]; over4[i * 4 + k] = o[k]; glow4[i * 4 + k] = g[k]; }
        for (int k = 0; k < 3; ++k) mul3[i * 3 + k] = m[k];
    }
    return count;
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

// (#2785 PR 2) The looks are lighting.fs's constant arrays as they were (layerOf, roughOf, bumpOf, shinyOf), ash's
// darkening, the mana field's tint and glow, and the buried-rock ids (0, 3, 9-13): moving them must not change a pixel.
TEST(TerrainMaterial, LooksMatchTheShaderTablesTheyReplaced) {
    const float layerOf[] = { 6.0f, 0.0f, 5.0f, 6.0f, 1.0f, 2.0f, 3.0f, 4.0f, 7.0f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 0.0f, 2.0f, 10.0f, 5.0f };
    const float roughOf[] = { 0.75f, 0.95f, 0.15f, 0.35f, 0.9f, 0.85f, 0.95f, 0.7f, 0.6f, 0.65f, 0.75f, 0.85f, 0.75f, 0.45f, 0.7f, 0.9f, 0.45f, 0.95f, 0.95f, 0.6f, 0.15f };
    const float bumpOf[] = { 1.0f, 0.8f, 0.6f, 1.0f, 0.7f, 1.0f, 0.7f, 0.5f, 0.6f, 1.0f, 1.0f, 0.8f, 0.8f, 0.5f, 1.0f, 0.5f, 0.4f, 0.5f, 0.6f, 1.0f, 0.3f };
    const float shinyOf[] = { 0.0f, 0.0f, 1.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.3f, 0.25f, 0.15f, 0.1f, 0.0f, 0.05f, 0.4f, 0.2f, 0.0f, 0.45f, 0.0f, 0.0f, 0.15f, 1.0f };
    // The materials the shader's tables held (through the mana field); later ones were born as data rows.
    constexpr int kOld = (int)VoxelMaterial::ManaField + 1;
    ASSERT_EQ(sizeof(layerOf) / sizeof(layerOf[0]), (size_t)kOld);
    float s[4 * kTerrainMaterialsMax], m[3 * kTerrainMaterialsMax], o[4 * kTerrainMaterialsMax], g[4 * kTerrainMaterialsMax];
    ASSERT_EQ(TerrainMaterial_ShaderTable(s, m, o, g), (int)VoxelMaterial::Count);
    // (#1471) The fungal mat glows, is soft and is no buried rock.
    const int myc = (int)VoxelMaterial::Mycelium;
    EXPECT_GT(g[myc * 4 + 1], 0.05f) << "mycelium glow";
    EXPECT_LT(g[myc * 4 + 3], 0.5f);
    EXPECT_EQ(TerrainMaterial_Get(myc).pickTier, 0);
    for (int i = 0; i < kOld; ++i) {
        EXPECT_EQ(s[i * 4 + 0], layerOf[i]) << kKeys[i];
        EXPECT_EQ(s[i * 4 + 1], roughOf[i]) << kKeys[i];
        EXPECT_EQ(s[i * 4 + 2], bumpOf[i]) << kKeys[i];
        EXPECT_EQ(s[i * 4 + 3], shinyOf[i]) << kKeys[i];
        const bool ash = i == (int)VoxelMaterial::Ash, mana = i == (int)VoxelMaterial::ManaField;
        EXPECT_EQ(m[i * 3 + 0], ash ? 0.40f : 1.0f) << kKeys[i];
        EXPECT_EQ(m[i * 3 + 2], ash ? 0.37f : 1.0f) << kKeys[i];
        EXPECT_EQ(o[i * 4 + 3], mana ? 0.6f : 0.0f) << kKeys[i];
        EXPECT_EQ(g[i * 4 + 2], mana ? 0.6f : 0.0f) << kKeys[i];
        EXPECT_EQ(g[i * 4 + 3] > 0.5f, i == 0 || i == 3 || (i >= 9 && i <= 13)) << kKeys[i] << ": buried rock";
    }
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
