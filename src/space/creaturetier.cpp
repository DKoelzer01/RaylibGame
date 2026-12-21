#include "creaturetier.h"
#include "skills.h"
#include "gearloot.h" // (#3355) the species' loot row: its source and pool tier

#include <algorithm> // std::clamp: the elite loot fallback caps its source at creature_t2
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>

// (#3355, PR A) The tier table (resources/data/creature_tiers.txt): which tier each species in animals.txt is. Loaded
// once from the data file; a test loads its own text.
namespace {
struct State {
    std::map<std::string, int> tiers; // species id -> tier 1-5
    bool loaded = false;
};
State st;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}
// A whole integer: strtol leaves `*end == '\0'`, so "2x" is no tier.
bool ToInt(const std::string& v, long& out) {
    char* end = nullptr;
    const long n = strtol(v.c_str(), &end, 10);
    if (!end || end == v.c_str() || *end != '\0') return false;
    out = n;
    return true;
}
void EnsureLoaded() { if (!st.loaded) CreatureTiers_Load(); }
} // namespace

bool CreatureTiers_LoadText(const std::string& text, std::string& error) {
    State p; // parse into a fresh state: an error leaves the previous one alone
    error.clear();
    std::istringstream in(text);
    std::string line;
    int lineNo = 0;
    auto bad = [&](const std::string& why) { error = "creature_tiers.txt:" + std::to_string(lineNo) + ": " + why; return false; };
    while (std::getline(in, line)) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ls(line);
        std::string word, id, tierText, extra;
        ls >> word >> id >> tierText;
        if (word.empty()) return bad("empty line");
        if (word != "tier") return bad("unknown line '" + word + "'");
        if (id.empty()) return bad("tier <species_id> <n>");
        if (tierText.empty()) return bad("tier '" + id + "' needs a tier 1-5");
        if (ls >> extra) return bad("tier '" + id + "' needs a tier 1-5");
        long tier = 0;
        if (!ToInt(tierText, tier)) return bad("tier '" + id + "' is a number 1-5");
        if (tier < 1 || tier > 5) return bad("tier '" + id + "' is 1-5");
        if (p.tiers.count(id)) return bad("tier '" + id + "' is listed twice");
        p.tiers[id] = (int)tier;
    }
    st = std::move(p); // every line was good: swap the table in
    st.loaded = true;
    return true;
}

bool CreatureTiers_Load(const char* path) {
    std::ifstream f(path, std::ios::binary);
    std::string error;
    if (!f) { printf("creature_tiers: can't read %s\n", path); st.loaded = true; return false; } // (an empty table: every species falls back to its band)
    std::stringstream ss; ss << f.rdbuf();
    if (!CreatureTiers_LoadText(ss.str(), error)) { printf("%s\n", error.c_str()); st.loaded = true; return false; }
    return true;
}

bool CreatureTiers_Has(const std::string& speciesId) {
    EnsureLoaded();
    return st.tiers.count(speciesId) != 0;
}

int Creature_Tier(const std::string& speciesId, float maxHealth) {
    EnsureLoaded();
    const auto it = st.tiers.find(speciesId);
    if (it != st.tiers.end()) return it->second;
    return Skills_CreatureTier(maxHealth); // not listed: the creature's own health band
}

int Creature_LootTier(const std::string& speciesId, float maxHealth, bool elite, std::string& sourceId) {
    const int lootTier = GearLoot_CreatureTier(speciesId, sourceId);
    if (lootTier >= 0) return lootTier; // the species' loot row wins
    if (!elite) return -1; // a plain creature with no loot row drops no gear
    const int tier = Creature_Tier(speciesId, maxHealth);
    sourceId = "creature_t" + std::to_string(std::clamp(tier, 1, 2)); // an elite always drops: only creature_t1/t2 exist
    return tier; // its own tier picks the pool, so a tier 3 elite rolls out of creature_t2's pool tier 3
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
struct CreatureTierGuard { // the shipped file back after a test swaps the table through CreatureTiers_LoadText
    ~CreatureTierGuard() { CreatureTiers_Load(); }
};
}

// (#3355, PR A) The shipped table: the file's tier wins over the health band, and every species of animals.txt is
// listed, so no species falls back by accident.
TEST(CreatureTier, ShippedTable) {
    CreatureTierGuard guard;
    ASSERT_TRUE(CreatureTiers_Load());
    EXPECT_EQ(Creature_Tier("lost_miner", 30.0f), 2);
    EXPECT_EQ(Creature_Tier("cave_scavenger", 40.0f), 1) << "the file wins over the health band";
    EXPECT_EQ(Creature_Tier("thornback", 45.0f), 2);
    EXPECT_EQ(Creature_Tier("unlisted_x", 6.0f), 1) << "not listed: the health band";
    EXPECT_EQ(Creature_Tier("unlisted_x", 40.0f), 3);
    std::ifstream f("resources/data/animals.txt");
    ASSERT_TRUE(f) << "resources/data/animals.txt is missing";
    std::string line;
    int lineNo = 0;
    while (std::getline(f, line)) {
        ++lineNo;
        const size_t bar = line.find('|');
        const std::string id = Trim(bar == std::string::npos ? line : line.substr(0, bar));
        if (id.empty() || id[0] == '#') continue;
        EXPECT_TRUE(CreatureTiers_Has(id)) << "animals.txt line " << lineNo << ": species '" << id << "' has no tier";
    }
}

// (#3355, PR A) A bad line is refused with the line it is on, and the table stays as it was.
TEST(CreatureTier, BadLinesFail) {
    CreatureTierGuard guard;
    ASSERT_TRUE(CreatureTiers_Load());
    std::string error;
    EXPECT_FALSE(CreatureTiers_LoadText("tier shade 0\n", error));
    EXPECT_NE(error.find("creature_tiers.txt:1"), std::string::npos) << error;
    EXPECT_FALSE(CreatureTiers_LoadText("tier shade 6\n", error));
    EXPECT_NE(error.find("creature_tiers.txt:1"), std::string::npos) << error;
    EXPECT_FALSE(CreatureTiers_LoadText("tier shade 1\ntier shade 2\n", error));
    EXPECT_NE(error.find("creature_tiers.txt:2"), std::string::npos) << error;
    EXPECT_FALSE(CreatureTiers_LoadText("tier shade\n", error));
    EXPECT_NE(error.find("creature_tiers.txt:1"), std::string::npos) << error;
    EXPECT_FALSE(CreatureTiers_LoadText("beast shade 2\n", error));
    EXPECT_NE(error.find("creature_tiers.txt:1"), std::string::npos) << error;
    EXPECT_EQ(Creature_Tier("shade", 12.0f), 1) << "the refused loads left the shipped table alone";
    EXPECT_TRUE(CreatureTiers_Has("lost_miner"));
}

// (#3355) An elite of a species with no loot row falls back to creature_t1/t2; a species with a row keeps its own.
TEST(CreatureTier, LootTierFallback) {
    ASSERT_TRUE(GearLoot_Load());
    std::string src;
    EXPECT_EQ(Creature_LootTier("thornback", 30.0f, false, src), -1);
    EXPECT_TRUE(src.empty());
    EXPECT_EQ(Creature_LootTier("thornback", 30.0f, true, src), 2); // tier 2: creature_t2
    EXPECT_EQ(src, "creature_t2");
    EXPECT_EQ(Creature_LootTier("woolback", 30.0f, true, src), 1); // tier 1: creature_t1
    EXPECT_EQ(src, "creature_t1");
    EXPECT_EQ(Creature_LootTier("dusk_stalker", 30.0f, true, src), 3); // tier 3 out of creature_t2's pool
    EXPECT_EQ(src, "creature_t2");
    EXPECT_EQ(Creature_LootTier("lost_miner", 30.0f, true, src), 2); // its loot row wins over the fallback
    EXPECT_EQ(src, "creature_t2");
    EXPECT_EQ(Creature_LootTier("cave_scavenger", 30.0f, false, src), 1);
    EXPECT_EQ(src, "creature_t1");
    EXPECT_EQ(Creature_LootTier("cave_scavenger", 30.0f, true, src), 1);
    EXPECT_EQ(src, "creature_t1");
}
#endif
