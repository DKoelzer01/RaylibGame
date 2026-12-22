#include "structplan.h"
#include "plots.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

// Parse a comma-separated list of name:weight pairs into a vector.
std::vector<std::pair<std::string, float>> ParseWeights(const std::string& s) {
    std::vector<std::pair<std::string, float>> result;
    std::stringstream ss(s);
    std::string token;
    while (std::getline(ss, token, ',')) {
        size_t colon = token.find(':');
        if (colon != std::string::npos) {
            result.push_back({ token.substr(0, colon), std::atof(token.substr(colon + 1).c_str()) });
        }
    }
    return result;
}

// Parse a comma-separated list of plain strings.
std::vector<std::string> ParseStrings(const std::string& s) {
    std::vector<std::string> result;
    std::stringstream ss(s);
    std::string token;
    while (std::getline(ss, token, ',')) {
        if (!token.empty()) result.push_back(token);
    }
    return result;
}

// Parse pal=role:item,role:item,... into SpPalette.
SpPalette ParsePalette(const std::string& s) {
    SpPalette p;
    std::stringstream ss(s);
    std::string token;
    while (std::getline(ss, token, ',')) {
        size_t colon = token.find(':');
        if (colon == std::string::npos) continue;
        std::string role = token.substr(0, colon);
        std::string item = token.substr(colon + 1);
        if (role == "plinth") p.plinth = item;
        else if (role == "wall") p.wall = item;
        else if (role == "trim") p.trim = item;
        else if (role == "floor") p.floor = item;
        else if (role == "roof") p.roof = item;
        else if (role == "glass") p.glass = item;
        else if (role == "accent") p.accent = item;
    }
    return p;
}

const std::map<std::string, BuildingStyle>& BuildStyles() {
    static const std::map<std::string, BuildingStyle> styles = []() -> std::map<std::string, BuildingStyle> {
        std::map<std::string, BuildingStyle> map;
        FILE* f = fopen("resources/data/building_styles.txt", "r");
        if (!f) return map;
        char line[4096];
        while (fgets(line, sizeof line, f)) {
            // Strip trailing \r\n
            line[strcspn(line, "\r\n")] = 0;
            // Skip comments and blank lines
            if (line[0] == '#') continue;
            bool blank = true;
            for (const char* c = line; *c; ++c) { if (*c != ' ' && *c != '\t') { blank = false; break; } }
            if (blank) continue;

            // Tokenize on whitespace
            std::vector<std::string> tokens;
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) tokens.push_back(tok);
            if (tokens.empty()) continue;

            // First token is the culture (map key)
            std::string culture = tokens[0];
            BuildingStyle& s = map[culture];
            s.culture = culture;

            // Parse key=value tokens
            for (size_t i = 1; i < tokens.size(); ++i) {
                const std::string& t = tokens[i];
                size_t eq = t.find('=');
                if (eq == std::string::npos) continue;
                std::string key = t.substr(0, eq);
                std::string val = t.substr(eq + 1);

                if (key == "era") s.era = val;
                else if (key == "ancestry") s.ancestry = val;
                else if (key == "construction") s.construction = val;
                else if (key == "local_stone") s.localStone = (val == "yes");
                else if (key == "storey") s.storeyCells = std::atoi(val.c_str());
                else if (key == "plinth_courses") s.plinthCourses = std::atoi(val.c_str());
                else if (key == "pitch") s.pitch = std::atof(val.c_str());
                else if (key == "overhang") s.overhang = std::atof(val.c_str());
                else if (key == "band") s.band = val;
                else if (key == "corner") s.corner = val;
                else if (key == "win_trim") s.winTrim = val;
                else if (key == "frame_posts") s.framePosts = std::atoi(val.c_str());
                else if (key == "durability_bias") s.durabilityBias = std::atof(val.c_str());
                else if (key == "clear_above") s.clearAbove = std::atof(val.c_str()); // (#3980)
                else if (key == "win_frame") s.windowFrame = val;
                else if (key == "win_w") s.windowW = std::atoi(val.c_str());
                else if (key == "win_h") s.windowH = std::atoi(val.c_str());
                else if (key == "win_sill") s.windowSill = std::atoi(val.c_str());
                else if (key == "win_spacing") s.windowSpacing = std::atoi(val.c_str());
                else if (key == "win_shutters") s.windowShutters = (val == "1");
                else if (key == "win_sill_out") s.windowSillOut = (val == "yes" || val == "1");
                else if (key == "win_recess") s.windowRecess = (val == "yes" || val == "1"); // (#3244 P1)
                else if (key == "relief") { // (#3244 P0) name:int,name:int
                    size_t pos = 0;
                    while (pos <= val.size()) {
                        size_t comma = val.find(',', pos); if (comma == std::string::npos) comma = val.size();
                        const std::string tok = val.substr(pos, comma - pos);
                        const size_t colon = tok.find(':');
                        if (!tok.empty()) s.relief.emplace_back(tok.substr(0, colon), colon == std::string::npos ? 1 : std::atoi(tok.c_str() + colon + 1));
                        pos = comma + 1;
                    }
                }
                else if (key == "door_w") s.doorW = std::atoi(val.c_str());
                else if (key == "door_h") s.doorH = std::atoi(val.c_str());
                else if (key == "door_top") s.doorTop = val;
                else if (key == "door_trim") s.doorTrim = val;
                else if (key == "columns") s.columns = std::atoi(val.c_str());
                else if (key == "stairs") s.stairs = (val == "yes");
                else if (key == "pal") s.palette = ParsePalette(val);
                else if (key == "roofs") s.roofs = ParseWeights(val);
                else if (key == "roof_span") s.roofSpan = ParseWeights(val);
                else if (key == "roof_ridges") s.roofRidges = std::atoi(val.c_str());
                else if (key == "roof_wide") s.roofWide = val;
                else if (key == "roof_low") s.roofLow = std::atoi(val.c_str());
                else if (key == "features") s.features = ParseWeights(val);
                else if (key == "extras") s.extras = ParseWeights(val);
                else if (key == "forms") s.forms = ParseWeights(val);
                else if (key == "kinds") s.kinds = ParseStrings(val);
                else if (key == "decor") s.decor = ParseStrings(val);
                else if (key == "grid") s.grid = StructStyle_ParseGrid(culture.c_str(), val);
                // Unknown keys ignored
            }
        }
        fclose(f);
        return map;
    }();
    return styles;
}

} // namespace

const BuildingStyle* StructStyle_Get(const std::string& culture) {
    const auto& map = BuildStyles();
    auto it = map.find(culture);
    if (it == map.end()) return nullptr;
    return &it->second;
}

int StructStyle_ParseGrid(const char* culture, const std::string& val) {
    if (val == "1") return 1;
    if (val == "2") return 2;
    fprintf(stderr, "building_styles.txt: culture %s grid=%s is not 1 or 2; keeping 2\n", culture, val.c_str());
    return 2;
}
int SpUnit(const StructPlan& p) {
    const BuildingStyle* st = p.culture.empty() ? nullptr : StructStyle_Get(p.culture);
    return st != nullptr ? st->grid : 2;
}
PartType SpUnitPart(int u) { return u == 1 ? PartType::Cube : PartType::Block; }

#ifdef RAYLIBGAME_UNIT_TESTS
// (#3563 R3) Test-only: temporarily set a culture's registered style grid for the scope. The registry is a
// const map; std::map nodes are stable, so the const_cast'd pointer stays valid for the scope.
StructStyleGridOverride::StructStyleGridOverride(const std::string& culture, int grid) {
    auto& styles = const_cast<std::map<std::string, BuildingStyle>&>(BuildStyles());
    auto it = styles.find(culture);
    style = it == styles.end() ? nullptr : &it->second;
    if (style != nullptr) { oldGrid = style->grid; style->grid = grid; }
}
StructStyleGridOverride::~StructStyleGridOverride() { if (style != nullptr) style->grid = oldGrid; }
#endif

namespace {

// Size classes the generator may pick from; empty when the file is missing.
const std::vector<std::string>& EnabledSizeClasses() {
    static const std::vector<std::string> classes = []() -> std::vector<std::string> {
        std::vector<std::string> result;
        FILE* f = fopen("resources/data/building_kinds.txt", "r");
        if (!f) return result;
        char line[4096];
        while (fgets(line, sizeof line, f)) {
            // Strip trailing \r\n
            line[strcspn(line, "\r\n")] = 0;
            // Skip comments and blank lines
            if (line[0] == '#') continue;
            bool blank = true;
            for (const char* c = line; *c; ++c) { if (*c != ' ' && *c != '\t') { blank = false; break; } }
            if (blank) continue;

            std::vector<std::string> tokens;
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) tokens.push_back(tok);
            if (tokens.empty() || tokens[0] != "enabled_sizes") continue;

            // The size classes follow the keyword, space-separated
            for (size_t i = 1; i < tokens.size(); ++i) result.push_back(tokens[i]);
        }
        fclose(f);
        return result;
    }();
    return classes;
}

const std::map<std::string, StructKind>& BuildKinds() {
    static const std::map<std::string, StructKind> kinds = []() -> std::map<std::string, StructKind> {
        std::map<std::string, StructKind> map;
        FILE* f = fopen("resources/data/building_kinds.txt", "r");
        if (!f) return map;
        char line[4096];
        while (fgets(line, sizeof line, f)) {
            // Strip trailing \r\n
            line[strcspn(line, "\r\n")] = 0;
            // Skip comments and blank lines
            if (line[0] == '#') continue;
            bool blank = true;
            for (const char* c = line; *c; ++c) { if (*c != ' ' && *c != '\t') { blank = false; break; } }
            if (blank) continue;

            // Tokenize on whitespace
            std::vector<std::string> tokens;
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) tokens.push_back(tok);
            if (tokens.empty() || tokens[0] != "kind" || tokens.size() < 2) continue;

            // Second token is the kind name (map key)
            const std::string kind = tokens[1];
            StructKind& k = map[kind];
            k.name = kind;

            // Parse key=value tokens
            for (size_t i = 2; i < tokens.size(); ++i) {
                const std::string& t = tokens[i];
                size_t eq = t.find('=');
                if (eq == std::string::npos) continue;
                std::string key = t.substr(0, eq);
                std::string val = t.substr(eq + 1);

                if (key == "cultures") k.cultures = ParseStrings(val);
                else if (key == "sizes") {
                    // name:min-max per size class, footprint side lengths in metres
                    std::stringstream ss(val);
                    std::string token;
                    while (std::getline(ss, token, ',')) {
                        size_t colon = token.find(':');
                        if (colon == std::string::npos) continue;
                        size_t dash = token.find('-', colon + 1);
                        if (dash == std::string::npos) continue;
                        SpSizeClass sc;
                        sc.name = token.substr(0, colon);
                        sc.minSide = std::atof(token.substr(colon + 1, dash - colon - 1).c_str());
                        sc.maxSide = std::atof(token.substr(dash + 1).c_str());
                        k.sizes.push_back(sc);
                    }
                }
                else if (key == "storeys") {
                    size_t dash = val.find('-');
                    if (dash != std::string::npos) {
                        k.storeysMin = std::atoi(val.substr(0, dash).c_str());
                        k.storeysMax = std::atoi(val.substr(dash + 1).c_str());
                    }
                }
                else if (key == "forms") k.forms = ParseStrings(val);
                // Unknown keys ignored
            }
        }
        fclose(f);
        return map;
    }();
    return kinds;
}

} // namespace

const StructKind* StructKind_Get(const std::string& kind) {
    const auto& map = BuildKinds();
    auto it = map.find(kind);
    if (it == map.end()) return nullptr;
    return &it->second;
}

bool StructKind_SizeEnabled(const std::string& sizeClass) {
    const auto& classes = EnabledSizeClasses();
    for (const std::string& c : classes) {
        if (c == sizeClass) return true;
    }
    return false;
}

namespace {

// Building wear (#3244 E2): material durability from building_wear.txt; unlisted materials default to 0.5.
const std::map<std::string, float>& WearTable() {
    static const std::map<std::string, float> table = []() -> std::map<std::string, float> {
        std::map<std::string, float> map;
        FILE* f = fopen("resources/data/building_wear.txt", "r");
        if (!f) return map;
        char line[4096];
        while (fgets(line, sizeof line, f)) {
            // Strip trailing \r\n
            line[strcspn(line, "\r\n")] = 0;
            // Skip comments and blank lines
            if (line[0] == '#') continue;
            bool blank = true;
            for (const char* c = line; *c; ++c) { if (*c != ' ' && *c != '\t') { blank = false; break; } }
            if (blank) continue;

            // Two whitespace-separated tokens: material durability (0..1)
            std::vector<std::string> tokens;
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) tokens.push_back(tok);
            if (tokens.size() < 2) continue;

            map[tokens[0]] = std::atof(tokens[1].c_str());
        }
        fclose(f);
        return map;
    }();
    return table;
}

} // namespace

float StructWear_Durability(const std::string& material, const std::string& culture) {
    const auto& table = WearTable();
    auto it = table.find(material);
    float base = (it != table.end()) ? it->second : 0.5f;

    const BuildingStyle* style = StructStyle_Get(culture);
    float bias = style ? style->durabilityBias : 0.f;

    float v = base + bias;
    return v < 0.f ? 0.f : (v > 1.f ? 1.f : v);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

TEST(StructStyle, LoadsFourCultures) {
    for (const char* name : { "medieval", "colony", "native", "steampunk" }) {
        const BuildingStyle* s = StructStyle_Get(name);
        ASSERT_TRUE(s != nullptr) << "culture " << name << " not found";

        EXPECT_GE(BuildMaterialForItem(s->palette.plinth.c_str()), 0) << name << " plinth";
        EXPECT_GE(BuildMaterialForItem(s->palette.wall.c_str()), 0) << name << " wall";
        EXPECT_GE(BuildMaterialForItem(s->palette.trim.c_str()), 0) << name << " trim";
        EXPECT_GE(BuildMaterialForItem(s->palette.floor.c_str()), 0) << name << " floor";
        EXPECT_GE(BuildMaterialForItem(s->palette.roof.c_str()), 0) << name << " roof";
        EXPECT_GE(BuildMaterialForItem(s->palette.glass.c_str()), 0) << name << " glass";
        EXPECT_GE(BuildMaterialForItem(s->palette.accent.c_str()), 0) << name << " accent";

        float sum = 0.f;
        for (const auto& rw : s->roofs) sum += rw.second;
        EXPECT_NEAR(sum, 1.0f, 0.01f) << name << " roof weights";
    }
    EXPECT_EQ(StructStyle_Get("no_such_culture"), nullptr);
    EXPECT_EQ(StructStyle_Get("native")->ancestry, "native");
    EXPECT_EQ(StructStyle_Get("medieval")->era, "C");
    EXPECT_EQ(StructStyle_Get("native")->storeyCells, 8);
}

TEST(StructStyle, GridOverrideRestores) {
    // (#3563 R3) A scoped override sets the culture's grid; the destructor restores the registered value.
    ASSERT_EQ(StructStyle_Get("colony")->grid, 1); // colony is grid 1 (0.5 m cells) in the data
    {
        StructStyleGridOverride g("colony", 1);
        EXPECT_EQ(StructStyle_Get("colony")->grid, 1);
        EXPECT_EQ(StructStyle_Get("native")->grid, 2); // other cultures untouched
    }
    EXPECT_EQ(StructStyle_Get("colony")->grid, 1);
    StructStyleGridOverride missing("no_such_culture", 1); // unknown culture: no crash, nothing changes
    EXPECT_EQ(StructStyle_Get("no_such_culture"), nullptr);
}

TEST(StructUnit, Defaults) {
    BuildingStyle s;
    EXPECT_EQ(s.grid, 2);
    for (const char* name : { "medieval", "colony", "native", "steampunk" }) {
        const BuildingStyle* st = StructStyle_Get(name);
        ASSERT_TRUE(st != nullptr) << "culture " << name << " not found";
        EXPECT_EQ(st->grid, std::string(name) == "colony" ? 1 : 2) << name; // colony is grid 1 in the data (#3563)
    }
    StructPlan p;
    EXPECT_EQ(SpUnit(p), 2);
    p.culture = "no_such_culture";
    EXPECT_EQ(SpUnit(p), 2);
    p.culture = "medieval";
    EXPECT_EQ(SpUnit(p), 2);
    EXPECT_EQ(SpUnitPart(1), PartType::Cube);
    EXPECT_EQ(SpUnitPart(2), PartType::Block);
    EXPECT_EQ(SpUnitPart(3), PartType::Block);
}

TEST(StructUnit, GridToken) {
    const std::pair<const char*, int> pairs[] = {
        { "1", 1 }, { "2", 2 }, { "3", 2 }, { "", 2 }, { "01", 2 },
    };
    for (const auto& pair : pairs) {
        EXPECT_EQ(StructStyle_ParseGrid("x", pair.first), pair.second);
    }
}

TEST(StructKinds, SizeClassSides) {
    for (const char* name : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(name);
        ASSERT_TRUE(k != nullptr) << "kind " << name << " not found";
        ASSERT_EQ(k->sizes.size(), 4u) << name << " size classes";

        bool seenTiny = false, seenSmall = false, seenMedium = false, seenLarge = false;
        for (const SpSizeClass& sc : k->sizes) {
            if (sc.name == "tiny") {
                seenTiny = true;
                EXPECT_NEAR(sc.minSide, 6.f, 0.0001f) << name << " tiny min";
                EXPECT_NEAR(sc.maxSide, 10.f, 0.0001f) << name << " tiny max";
            } else if (sc.name == "small") {
                seenSmall = true;
                if (std::string(name) == "cottage") {
                    EXPECT_NEAR(sc.minSide, 8.f, 0.0001f) << name << " small min";
                    EXPECT_NEAR(sc.maxSide, 12.f, 0.0001f) << name << " small max";
                } else {
                    EXPECT_NEAR(sc.minSide, 10.f, 0.0001f) << name << " small min";
                    EXPECT_NEAR(sc.maxSide, 20.f, 0.0001f) << name << " small max";
                }
            } else if (sc.name == "medium") {
                seenMedium = true;
                if (std::string(name) == "cottage") {
                    EXPECT_NEAR(sc.minSide, 12.f, 0.0001f) << name << " medium min";
                    EXPECT_NEAR(sc.maxSide, 16.f, 0.0001f) << name << " medium max";
                } else {
                    EXPECT_NEAR(sc.minSide, 15.f, 0.0001f) << name << " medium min";
                    EXPECT_NEAR(sc.maxSide, 30.f, 0.0001f) << name << " medium max";
                }
            } else if (sc.name == "large") {
                seenLarge = true;
                if (std::string(name) == "cottage") {
                    EXPECT_NEAR(sc.minSide, 16.f, 0.0001f) << name << " large min";
                    EXPECT_NEAR(sc.maxSide, 22.f, 0.0001f) << name << " large max";
                } else {
                    EXPECT_NEAR(sc.minSide, 22.f, 0.0001f) << name << " large min";
                    EXPECT_NEAR(sc.maxSide, 45.f, 0.0001f) << name << " large max";
                }
            }
        }
        EXPECT_TRUE(seenTiny) << name << " missing tiny";
        EXPECT_TRUE(seenSmall) << name << " missing small";
        EXPECT_TRUE(seenMedium) << name << " missing medium";
        EXPECT_TRUE(seenLarge) << name << " missing large";
        EXPECT_TRUE(k->storeysMin >= 1) << name << " storeysMin";
        EXPECT_TRUE(k->storeysMax >= k->storeysMin) << name << " storeysMax";
    }
}

TEST(StructKinds, SizesEnabled) {
    EXPECT_TRUE(StructKind_SizeEnabled("tiny"));
    EXPECT_TRUE(StructKind_SizeEnabled("small"));
    EXPECT_TRUE(StructKind_SizeEnabled("medium"));
    EXPECT_TRUE(StructKind_SizeEnabled("large"));
    EXPECT_FALSE(StructKind_SizeEnabled("huge"));
}

TEST(StructWear, DurabilityTable) {
    EXPECT_NEAR(StructWear_Durability("stone_brick", "medieval"), 0.9f, 0.0001f);
    EXPECT_NEAR(StructWear_Durability("stone_brick", "colony"), 1.0f, 0.0001f); // 0.9 + 0.1
    EXPECT_NEAR(StructWear_Durability("glass", "native"), 0.4f, 0.0001f);       // 0.1 + 0.3
    EXPECT_NEAR(StructWear_Durability("brick", "native"), 1.0f, 0.0001f);       // 0.8 + 0.3, clamped
    EXPECT_NEAR(StructWear_Durability("no_such_material", "medieval"), 0.5f, 0.0001f);
    EXPECT_NEAR(StructWear_Durability("stone_brick", "no_such_culture"), 0.9f, 0.0001f);
}

TEST(StructWear, EveryBuildMaterialHasARow) { // (#3244)
    ASSERT_FALSE(WearTable().empty()) << "resources/data/building_wear.txt (tests run from the repo root)";
    for (int i = 0; i < BuildMaterialCount(); ++i)
        EXPECT_EQ(WearTable().count(GetBuildMaterial(i).item), 1u) << GetBuildMaterial(i).item;
}

TEST(StructStyle, ExtrasParsed) {
    struct Expected { const char* name; std::vector<std::pair<std::string, float>> pairs; };
    const Expected tests[] = {
        { "medieval",  { { "bay", 0.35f }, { "porch", 0.3f }, { "annex", 0.25f }, { "tower", 0.15f } } },
        { "colony",    { { "annex", 0.4f }, { "porch", 0.2f }, { "tower", 0.1f } } },
        { "native",    { { "porch", 0.5f }, { "tower", 0.3f }, { "bay", 0.1f } } },
        { "steampunk", { { "annex", 0.35f }, { "tower", 0.3f }, { "bay", 0.15f } } },
    };
    for (const auto& t : tests) {
        const BuildingStyle* s = StructStyle_Get(t.name);
        ASSERT_TRUE(s != nullptr) << t.name << " not found";
        ASSERT_EQ(s->extras.size(), t.pairs.size()) << t.name << " extras count";
        for (size_t i = 0; i < t.pairs.size(); ++i) {
            EXPECT_EQ(s->extras[i].first, t.pairs[i].first) << t.name << " extras[" << i << "] name";
            EXPECT_NEAR(s->extras[i].second, t.pairs[i].second, 0.0001f) << t.name << " extras[" << i << "] chance";
        }
    }
}

TEST(StructStyle, StairsKey) {
    const BuildingStyle* medieval = StructStyle_Get("medieval");
    const BuildingStyle* native = StructStyle_Get("native");
    const BuildingStyle* steampunk = StructStyle_Get("steampunk");
    const BuildingStyle* colony = StructStyle_Get("colony");
    ASSERT_TRUE(medieval != nullptr); ASSERT_TRUE(native != nullptr);
    ASSERT_TRUE(steampunk != nullptr); ASSERT_TRUE(colony != nullptr);
    EXPECT_TRUE(medieval->stairs); EXPECT_TRUE(native->stairs);
    EXPECT_TRUE(steampunk->stairs); EXPECT_FALSE(colony->stairs);
}

TEST(StructStyle, RoofSpanKeys) {
    // Find one roof kind's widest span in the vector; -1 when the key is absent.
    auto spanOf = [](const BuildingStyle* s, const std::string& kind) {
        for (const auto& rs : s->roofSpan) if (rs.first == kind) return rs.second;
        return -1.f;
    };

    const BuildingStyle* medieval = StructStyle_Get("medieval");
    const BuildingStyle* steampunk = StructStyle_Get("steampunk");
    const BuildingStyle* colony = StructStyle_Get("colony");
    const BuildingStyle* native = StructStyle_Get("native");
    ASSERT_TRUE(medieval != nullptr); ASSERT_TRUE(steampunk != nullptr);
    ASSERT_TRUE(colony != nullptr); ASSERT_TRUE(native != nullptr);

    EXPECT_FLOAT_EQ(spanOf(medieval, "gable"), 8.f);
    EXPECT_FLOAT_EQ(spanOf(medieval, "hip"), 10.f);
    EXPECT_EQ(medieval->roofRidges, 3);
    EXPECT_EQ(medieval->roofWide, "flat");

    EXPECT_EQ(steampunk->roofRidges, 2);
    EXPECT_EQ(steampunk->roofWide, "sawtooth");

    EXPECT_FLOAT_EQ(spanOf(colony, "shed"), 2.f);

    EXPECT_EQ(native->roofWide, "dome_on_flat");
}

TEST(StructStyle, RoofLowKey) {
    const BuildingStyle* medieval = StructStyle_Get("medieval");
    const BuildingStyle* steampunk = StructStyle_Get("steampunk");
    const BuildingStyle* colony = StructStyle_Get("colony");
    const BuildingStyle* native = StructStyle_Get("native");
    ASSERT_TRUE(medieval != nullptr); ASSERT_TRUE(steampunk != nullptr);
    ASSERT_TRUE(colony != nullptr); ASSERT_TRUE(native != nullptr);

    EXPECT_EQ(medieval->roofLow, 5);
    EXPECT_EQ(steampunk->roofLow, 4);
    EXPECT_EQ(colony->roofLow, 4);
    EXPECT_EQ(native->roofLow, 0);
}

TEST(StructStyle, FacadeKeys) {
    const BuildingStyle* medieval = StructStyle_Get("medieval");
    const BuildingStyle* steampunk = StructStyle_Get("steampunk");
    const BuildingStyle* colony = StructStyle_Get("colony");
    const BuildingStyle* native = StructStyle_Get("native");
    ASSERT_TRUE(medieval != nullptr); ASSERT_TRUE(steampunk != nullptr);
    ASSERT_TRUE(colony != nullptr); ASSERT_TRUE(native != nullptr);

    EXPECT_EQ(medieval->framePosts, 3);
    EXPECT_EQ(medieval->band, "trim");
    EXPECT_EQ(medieval->corner, "trim");
    EXPECT_EQ(medieval->winTrim, "trim");

    EXPECT_EQ(native->corner, "column");
    EXPECT_EQ(colony->winTrim, "none");

    EXPECT_EQ(steampunk->corner, "none");
    EXPECT_EQ(steampunk->framePosts, 0);

    EXPECT_TRUE(medieval->windowSillOut);
    EXPECT_TRUE(steampunk->windowSillOut);
    EXPECT_TRUE(native->windowSillOut);
    EXPECT_FALSE(colony->windowSillOut);
}

} // namespace

#endif // RAYLIBGAME_UNIT_TESTS
