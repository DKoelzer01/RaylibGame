#include "transmute.h"
#include "tome.h"  // Aspects_Of
#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>

namespace {
std::map<std::string, int> gSets;
std::set<std::string> gGems, gDeny;
}

bool Transmute_LoadText(const std::string& text, std::string& error) {
    std::map<std::string, int> sets;
    std::set<std::string> gems, deny;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        // strip trailing '\r'
        if (!line.empty() && line.back() == '\r') line.pop_back();
        // skip empty after leading spaces or comment lines
        const size_t a = line.find_first_not_of(" \t");
        if (a == std::string::npos || line[a] == '#') continue;
        std::istringstream ls(line);
        std::string w; ls >> w;
        if (w == "set") {
            std::string name; std::string val;
            ls >> name >> val;
            if (name.empty() || val.empty()) {
                error = "transmute.txt line " + std::to_string(lineNo) + ": missing name or value";
                return false;
            }
            const char* kValid[] = { "circle", "refined", "true", "chamber_lv", "chamber_mv", "gem_cap", "aether_per_point", "strain_tenths_per_point" };
            bool ok = false;
            for (const char* kv : kValid) if (name == kv) { ok = true; break; }
            if (!ok) {
                error = "transmute.txt line " + std::to_string(lineNo) + ": unknown set name '" + name + "'";
                return false;
            }
            if (sets.count(name)) {
                error = "transmute.txt line " + std::to_string(lineNo) + ": duplicate set '" + name + "'";
                return false;
            }
            bool allDigits = std::all_of(val.begin(), val.end(), [](char c) { return c >= '0' && c <= '9'; });
            if (!allDigits || val.empty()) {
                error = "transmute.txt line " + std::to_string(lineNo) + ": value is not all digits";
                return false;
            }
            int v = atoi(val.c_str());
            if (name != "aether_per_point" && name != "strain_tenths_per_point" && v > 850) {
                error = "transmute.txt line " + std::to_string(lineNo) + ": value exceeds 850";
                return false;
            }
            sets[name] = v;
        } else if (w == "gem" || w == "deny") {
            std::string item; ls >> item;
            if (item.empty()) {
                error = "transmute.txt line " + std::to_string(lineNo) + ": missing item";
                return false;
            }
            if (w == "gem") gems.insert(item);
            else deny.insert(item);
        } else {
            error = "transmute.txt line " + std::to_string(lineNo) + ": unknown first word '" + w + "'";
            return false;
        }
    }
    gSets = std::move(sets);
    gGems = std::move(gems);
    gDeny = std::move(deny);
    return true;
}

bool Transmute_Load(const char* path) {
    std::ifstream f(path);
    if (!f) { fprintf(stderr, "transmute: cannot open %s\n", path); return false; }
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!Transmute_LoadText(ss.str(), error)) { fprintf(stderr, "transmute: %s\n", error.c_str()); return false; }
    return true;
}

int Transmute_Set(const std::string& name) {
    auto it = gSets.find(name);
    return it == gSets.end() ? 0 : it->second;
}

bool Transmute_IsGem(const std::string& item) {
    return gGems.count(item) != 0;
}

int Transmute_Points(const std::string& item) {
    const std::map<std::string, int>* a = Aspects_Of("item:" + item);
    if (!a) return 0;
    int sum = 0;
    for (const auto& kv : *a) sum += kv.second;
    return sum;
}

bool Transmute_Allowed(const std::string& from, const std::string& to, std::string* why) {
    if (from == to) {
        if (why) *why = "the same item";
        return false;
    }
    int pf = Transmute_Points(from);
    int pt = Transmute_Points(to);
    if (pf == 0 || pt == 0) {
        if (why) *why = "no aspects";
        return false;
    }
    if (gDeny.count(from) || gDeny.count(to)) {
        if (why) *why = "not allowed";
        return false;
    }
    const std::map<std::string, int>* a = Aspects_Of("item:" + from);
    const std::map<std::string, int>* b = Aspects_Of("item:" + to);
    if (!a || !b) {
        if (why) *why = "no aspects";
        return false;
    }
    bool shared = false;
    for (const auto& kv : *a) {
        if (b->count(kv.first)) { shared = true; break; }
    }
    if (!shared) {
        if (why) *why = "no shared aspect";
        return false;
    }
    if (Transmute_IsGem(to) && !Transmute_IsGem(from)) {
        if (why) *why = "a gem comes only from a gem";
        return false;
    }
    return true;
}

int Transmute_OutPer1000In(const std::string& from, const std::string& to, int ratePermille) {
    int pt = Transmute_Points(to);
    if (pt <= 0) return 0;
    int r = ratePermille;
    if (Transmute_IsGem(from) && Transmute_IsGem(to)) {
        r = std::min(r, Transmute_Set("gem_cap"));
    }
    return (int)(1000LL * Transmute_Points(from) * r / (pt * 1000LL));
}

int Transmute_AetherCost(const std::string& to, int count) {
    return Transmute_Points(to) * count * Transmute_Set("aether_per_point");
}

float Transmute_HandStrain(const std::string& to, int count) {
    if (count <= 0) return 0.0f;
    return (float)Transmute_Points(to) * (float)count * (float)Transmute_Set("strain_tenths_per_point") / 10.0f;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(Transmute, ShippedTableLoads) {
    ASSERT_TRUE(Transmute_Load()) << "resources/data/transmute.txt (tests run from the repo root)";
    EXPECT_EQ(Transmute_Set("true"), 700);
    EXPECT_EQ(Transmute_Set("gem_cap"), 500);
    EXPECT_EQ(Transmute_Set("aether_per_point"), 1);
    EXPECT_EQ(Transmute_Set("nonsense"), 0);
    EXPECT_TRUE(Transmute_IsGem("ruby"));
    EXPECT_FALSE(Transmute_IsGem("quartz"));
}

TEST(Transmute, RefusesBadText) {
    ASSERT_TRUE(Transmute_Load()) << "resources/data/transmute.txt";
    const char* bad[] = {
        "set circle 900\n",
        "set circle 400\nset circle 500\n",
        "set bogus 10\n",
        "set circle abc\n",
        "gem\n",
        "frobnicate x\n"
    };
    for (const char* b : bad) {
        std::string error;
        ASSERT_FALSE(Transmute_LoadText(b, error)) << error;
        ASSERT_GT(error.size(), 0u);
        ASSERT_EQ(Transmute_Set("true"), 700) << "shipped table should still load";
    }
}

TEST(Transmute, PointsAndAllowed) {
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt";
    ASSERT_TRUE(Transmute_Load()) << "resources/data/transmute.txt";
    EXPECT_EQ(Transmute_Points("iron_ingot"), 4);
    EXPECT_EQ(Transmute_Points("quartz"), 3);
    EXPECT_EQ(Transmute_Points("egg"), 2);
    EXPECT_EQ(Transmute_Points("no_such_item"), 0);
    std::string why;
    EXPECT_FALSE(Transmute_Allowed("iron_ingot", "egg", &why)) << why;
    EXPECT_EQ(why, "no shared aspect");
    EXPECT_FALSE(Transmute_Allowed("iron_ingot", "no_such_item", &why)) << why;
    EXPECT_EQ(why, "no aspects");
    EXPECT_FALSE(Transmute_Allowed("quartz", "ruby", &why)) << why;
    EXPECT_EQ(why, "a gem comes only from a gem");
    EXPECT_TRUE(Transmute_Allowed("ruby", "quartz", &why));
    EXPECT_FALSE(Transmute_Allowed("ruby", "ruby", &why));
}

TEST(Transmute, RatesAndCosts) {
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt";
    ASSERT_TRUE(Transmute_Load()) << "resources/data/transmute.txt";
    EXPECT_EQ(Transmute_OutPer1000In("ruby", "sapphire", 850), 500);
    EXPECT_EQ(Transmute_OutPer1000In("ruby", "sapphire", 400), 400);
    EXPECT_EQ(Transmute_OutPer1000In("ruby", "quartz", 700), 933);
    EXPECT_EQ(Transmute_OutPer1000In("no_such_item", "ruby", 700), 0);
    EXPECT_EQ(Transmute_AetherCost("sapphire", 3), 12);
}

// (#2391) A by-hand craft strains the player by the output's points; nothing for zero or a missing item.
TEST(Transmute, HandStrain) {
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt";
    ASSERT_TRUE(Transmute_Load()) << "resources/data/transmute.txt";
    EXPECT_EQ(Transmute_Set("strain_tenths_per_point"), 10);
    EXPECT_FLOAT_EQ(Transmute_HandStrain("iron_ingot", 2), 8.0f); // 4 points each, 1 strain a point
    EXPECT_FLOAT_EQ(Transmute_HandStrain("iron_ingot", 0), 0.0f);
    EXPECT_FLOAT_EQ(Transmute_HandStrain("no_such_item", 5), 0.0f);
}

// (#2392 P9) The yield order: circle < LV chamber < MV chamber, never above the 850 cap, and a better machine never returns fewer.
TEST(Transmute, ChamberYieldOrder) {
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt";
    ASSERT_TRUE(Transmute_Load()) << "resources/data/transmute.txt";
    const int circle = Transmute_Set("circle"), lv = Transmute_Set("chamber_lv"), mv = Transmute_Set("chamber_mv");
    EXPECT_EQ(lv, 750);
    EXPECT_EQ(mv, 850);
    EXPECT_LT(circle, lv);
    EXPECT_LT(lv, mv);
    EXPECT_LE(mv, 850);
    EXPECT_LE(Transmute_OutPer1000In("stone", "dirt", circle), Transmute_OutPer1000In("stone", "dirt", lv));
    EXPECT_LE(Transmute_OutPer1000In("stone", "dirt", lv), Transmute_OutPer1000In("stone", "dirt", mv));
    EXPECT_LT(Transmute_OutPer1000In("ruby", "sapphire", circle), Transmute_OutPer1000In("ruby", "sapphire", mv));
}
#endif
