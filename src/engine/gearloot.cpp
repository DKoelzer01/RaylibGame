#include "gearloot.h"
#include "composed.h"
#include "itemdata.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

// (#3352) The loot table (resources/data/loot_rarity.txt): which source drops gear, how often, with which rarity
// weights, which creature tiers feed it and what it may drop. Loaded once from the data file; a test loads its own
// text.
namespace {
struct State {
    std::vector<LootSource> sources;
    std::map<std::string, std::pair<std::string, int>> creatures; // species -> {source id, tier}
    std::map<int, std::vector<LootPoolItem>> pool;                // tier -> the items that tier can drop
    int perLevelPct = 2;   // the rarity weights gain this percent per combat level above the source's floor
    int capPct = 300;      // and never more than this percent over the written weights
    int hardPct = 125;     // hard difficulty (worldDifficulty 2) multiplies the weights by this percent
    int eliteChancePct = 250; // elite creatures multiply their source's drop chance by this percent
    int eliteRarePct = 200; // and multiply their Rare-and-better weights by this percent
    bool loaded = false;
};
State st;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r"), b = s.find_last_not_of(" \t\r");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}
std::vector<std::string> Fields(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream in(line);
    for (std::string f; std::getline(in, f, '|');) out.push_back(Trim(f));
    return out;
}
// A whole integer: strtol leaves `*end == '\0'`, so "10%" is no integer.
bool ToInt(const std::string& v, long& out) {
    char* end = nullptr;
    const long n = strtol(v.c_str(), &end, 10);
    if (!end || end == v.c_str() || *end != '\0') return false;
    out = n;
    return true;
}
void EnsureLoaded() { if (!st.loaded) GearLoot_Load(); }
} // namespace

bool GearLoot_LoadText(const std::string& text, std::string& error) {
    State p; // parse into a fresh state: an error leaves the previous one alone
    error.clear();
    std::istringstream in(text);
    std::string line;
    int lineNo = 0;
    auto bad = [&](const std::string& why) { error = "loot_rarity.txt:" + std::to_string(lineNo) + ": " + why; return false; };
    while (std::getline(in, line)) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::vector<std::string> f = Fields(line);
        if (f.empty() || f[0].empty()) return bad("empty line");
        std::string word, arg; // the first field is `<word> <arg>`: `odds` carries no arg
        { std::istringstream head(f[0]); head >> word >> arg; }
        if (word.empty()) return bad("empty line");
        if (word == "source") {
            // source <id> | chance <0-100> | weights a b c d e f | floor <0-5> | endgame <0|1>
            if (arg.empty()) return bad("source needs an id");
            LootSource s;
            s.id = arg;
            bool hasChance = false, hasWeights = false, hasUnique = false;
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream field(f[i]);
                std::string k;
                long v = 0;
                if (!(field >> k) || k.empty()) return bad("unknown field '" + f[i] + "'");
                if (k == "chance") {
                    if (hasChance || !(field >> v) || v < 0 || v > 100) return bad("chance is a percent 0-100");
                    std::string extra;
                    if (field >> extra) return bad("chance is a percent 0-100");
                    hasChance = true;
                    s.chance = (int)v;
                } else if (k == "weights") {
                    if (hasWeights) return bad("weights are 6 integers >= 0");
                    long w[6] = {};
                    for (int j = 0; j < 6; ++j) {
                        if (!(field >> w[j]) || w[j] < 0) return bad("weights are 6 integers >= 0");
                    }
                    long extra = 0;
                    if (field >> extra) return bad("weights are 6 integers >= 0");
                    for (int j = 0; j < 6; ++j) s.w[j] = (double)w[j];
                    hasWeights = true;
                } else if (k == "unique") {
                    if (hasUnique || !(field >> v) || v < 0 || v > 100) return bad("unique is a percent 0-100");
                    std::string extra;
                    if (field >> extra) return bad("unique is a percent 0-100");
                    hasUnique = true;
                    s.uniquePct = (int)v;
                } else if (k == "floor") {
                    if (!(field >> v) || v < 0 || v > 5) return bad("floor is 0-5");
                    std::string extra;
                    if (field >> extra) return bad("floor is 0-5");
                    s.floor = (int)v;
                } else if (k == "endgame") {
                    if (!(field >> v) || (v != 0 && v != 1)) return bad("endgame is 0 or 1");
                    std::string extra;
                    if (field >> extra) return bad("endgame is 0 or 1");
                    s.endgame = v == 1;
                } else return bad("unknown field '" + k + "'");
            }
            if (!hasChance) return bad("source needs a chance");
            if (!hasWeights) return bad("source needs 6 rarity weights");
            for (const LootSource& o : p.sources) if (o.id == s.id) return bad("source '" + s.id + "' is used twice");
            p.sources.push_back(s);
        } else if (word == "creature") {
            // creature <species> | source <id> | tier <n>
            if (arg.empty()) return bad("creature <species> | source <id> | tier <n>");
            const std::string species = arg;
            std::string srcId;
            long tier = 0;
            bool hasSource = false, hasTier = false;
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream field(f[i]);
                std::string k;
                long v = 0;
                if (!(field >> k) || k.empty()) return bad("unknown field '" + f[i] + "'");
                if (k == "source") {
                    if (hasSource || !(field >> srcId) || srcId.empty()) return bad("source <id>");
                    std::string extra;
                    if (field >> extra) return bad("source <id>");
                    hasSource = true;
                } else if (k == "tier") {
                    if (hasTier || !(field >> v) || v < 0) return bad("tier is a number >= 0");
                    std::string extra;
                    if (field >> extra) return bad("tier is a number >= 0");
                    hasTier = true;
                    tier = v;
                } else return bad("unknown field '" + k + "'");
            }
            if (!hasSource) return bad("creature <species> | source <id> | tier <n>");
            if (!hasTier) return bad("creature <species> | source <id> | tier <n>");
            bool known = false;
            for (const LootSource& s : p.sources) if (s.id == srcId) known = true;
            if (!known) return bad("creature '" + species + "' names unknown source '" + srcId + "'");
            p.creatures[species] = { srcId, (int)tier };
        } else if (word == "pool") {
            // pool <tier 0-20> | <cls> <head> <handle> <binding> | ...
            long n = 0;
            if (!ToInt(arg, n) || n < 0 || n > 20) return bad("tier is 0-20");
            if (p.pool.count((int)n)) return bad("pool " + std::to_string(n) + " is listed twice");
            std::vector<LootPoolItem>& items = p.pool[(int)n];
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream item(f[i]);
                LootPoolItem it;
                if (!(item >> it.cls >> it.head >> it.handle >> it.binding)) return bad("an entry is '<cls> <head> <handle> <binding>'");
                std::string extra;
                if (item >> extra) return bad("an entry is '<cls> <head> <handle> <binding>'");
                if (Composed_Class(it.cls) == nullptr) return bad("unknown class '" + it.cls + "'");
                if (it.handle == "-") it.handle.clear(); // '-' means the head's default handle
                if (it.binding == "-") it.binding.clear();
                items.push_back(it);
            }
        } else if (word == "odds") {
            // odds | per_level <pct> | cap <pct> | hard <pct> | elite_chance_mult <pct> | elite_rare_mult <pct>
            if (!arg.empty()) return bad("odds takes no argument");
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream field(f[i]);
                std::string k;
                long v = 0;
                if (!(field >> k) || k.empty()) return bad("unknown field '" + f[i] + "'");
                if (k == "per_level") {
                    if (!(field >> v) || v < 0) return bad("per_level is a percent >= 0");
                    std::string extra;
                    if (field >> extra) return bad("per_level is a percent >= 0");
                    p.perLevelPct = (int)v;
                } else if (k == "cap") {
                    if (!(field >> v) || v < 0) return bad("cap is a percent >= 0");
                    std::string extra;
                    if (field >> extra) return bad("cap is a percent >= 0");
                    p.capPct = (int)v;
                } else if (k == "hard") {
                    if (!(field >> v) || v < 0) return bad("hard is a percent >= 0");
                    std::string extra;
                    if (field >> extra) return bad("hard is a percent >= 0");
                    p.hardPct = (int)v;
                } else if (k == "elite_chance_mult") {
                    if (!(field >> v) || v < 0) return bad("elite_chance_mult is a percent >= 0");
                    std::string extra;
                    if (field >> extra) return bad("elite_chance_mult is a percent >= 0");
                    p.eliteChancePct = (int)v;
                } else if (k == "elite_rare_mult") {
                    if (!(field >> v) || v < 0) return bad("elite_rare_mult is a percent >= 0");
                    std::string extra;
                    if (field >> extra) return bad("elite_rare_mult is a percent >= 0");
                    p.eliteRarePct = (int)v;
                } else return bad("unknown field '" + k + "'");
            }
        } else return bad("unknown line '" + word + "'");
    }
    st = std::move(p); // every line was good: swap the table in
    st.loaded = true;
    return true;
}

bool GearLoot_Load(const char* path) {
    std::ifstream f(path, std::ios::binary);
    std::string error;
    if (!f) { printf("loot_rarity: can't read %s\n", path); st.loaded = true; return false; } // (an empty table: no source drops gear)
    std::stringstream ss; ss << f.rdbuf();
    if (!GearLoot_LoadText(ss.str(), error)) { printf("%s\n", error.c_str()); st.loaded = true; return false; }
    return true;
}

const LootSource* GearLoot_Source(const std::string& id) {
    EnsureLoaded();
    for (const LootSource& s : st.sources) if (s.id == id) return &s;
    return nullptr;
}
int GearLoot_CreatureTier(const std::string& species, std::string& sourceId) {
    EnsureLoaded();
    const auto it = st.creatures.find(species);
    if (it == st.creatures.end()) { sourceId.clear(); return -1; }
    sourceId = it->second.first;
    return it->second.second;
}
const std::vector<LootPoolItem>& GearLoot_Pool(int tier) {
    EnsureLoaded();
    static const std::vector<LootPoolItem> empty;
    auto it = st.pool.upper_bound(tier); // the pool line with the highest tier <= tier
    if (it == st.pool.begin()) return empty;
    --it;
    return it->second;
}

void GearLoot_Weights(const LootSource& s, const LootOdds& o, double out[6]) {
    for (int i = 0; i < 6; ++i) out[i] = s.w[i];
    const int floor = o.elite ? std::max(s.floor, 1) : s.floor;
    for (int i = 0; i < floor; ++i) out[i] = 0; // the floor: nothing rarer than the source's own floor drops
    if (!s.endgame) out[5] = 0; // Ancient only from endgame sources
    // Rare and up: the player's combat level lifts them, up to the cap; hard difficulty lifts them further.
    EnsureLoaded();
    const double m = std::min(st.capPct / 100.0, 1 + st.perLevelPct / 100.0 * o.combatLevel)
                   * (o.difficulty == 2 ? st.hardPct / 100.0 : 1.0);
    const double eliteRare = o.elite ? st.eliteRarePct / 100.0 : 1.0;
    for (int i = 2; i < 6; ++i) out[i] *= m * eliteRare;
}

int GearLoot_PickRarity(const LootSource& s, const LootOdds& o, GearRng& rng) {
    double w[6] = {};
    GearLoot_Weights(s, o, w);
    double sum = 0;
    for (int i = 0; i < 6; ++i) sum += w[i];
    const int floor = o.elite ? std::max(s.floor, 1) : s.floor;
    if (sum <= 0) return std::clamp(floor, 0, 5); // nothing to draw: the floor
    const double target = rng.next() * sum;
    double cumulative = 0;
    for (int i = 0; i < 6; ++i) {
        cumulative += w[i];
        if (cumulative > target) return i;
    }
    return 5; // unreachable: the last step always passes target < sum
}

uint64_t GearLoot_Seed(uint64_t worldSeed, const std::string& sourceKey, uint32_t player) {
    const std::string text = std::to_string(worldSeed) + "|" + sourceKey + "|" + std::to_string(player);
    uint64_t h = 14695981039346656037ull; // FNV-1a 64
    for (unsigned char c : text) { h ^= c; h *= 1099511628211ull; }
    return h;
}

GearDrop GearLoot_Roll(const std::string& sourceId, int tier, uint64_t worldSeed, const std::string& sourceKey, uint32_t player, const LootOdds& odds) {
    const LootSource* src = GearLoot_Source(sourceId);
    if (!src) return {}; // unknown source: no gear
    EnsureLoaded();
    GearSplitMix rng(GearLoot_Seed(worldSeed, sourceKey, player));
    const double chance = std::min(100.0, src->chance * (odds.elite ? st.eliteChancePct / 100.0 : 1.0));
    if (rng.next() * 100.0 >= chance) return {}; // (a) the source's chance: most rolls carry nothing
    const std::vector<LootPoolItem>& pool = GearLoot_Pool(tier);
    if (pool.empty()) return {}; // (b) this tier drops nothing yet
    const LootPoolItem& item = pool[std::min(pool.size() - 1, (size_t)(rng.next() * pool.size()))];
    const int rarity = GearLoot_PickRarity(*src, odds, rng); // (c)
    std::string data = Composed_MakeData(item.head, item.handle, item.binding);
    if (src->uniquePct > 0 && rng.next() * 100.0 < (double)src->uniquePct) { // (#3357) a fitting unique pins the drop
        const std::vector<std::string> kinds = Gear_KindsOf(item.cls);
        std::vector<const GearUnique*> fit; // (#3357) all fitting uniques
        for (const GearUnique& u : Gear_Uniques()) { // each fitting unique once, however many of its kinds match
            bool match = false;
            for (const std::string& k : u.kinds)
                for (const std::string& want : kinds) if (k == want) match = true;
            if (match) fit.push_back(&u);
        }
        if (!fit.empty()) {
            const GearUnique& u = *fit[rng.next() * fit.size()];
            std::string ud = ItemData::Set(data, "u", u.id);
            if (rarity > 0) ud = ItemData::SetInt(ud, "r", rarity);
            return { item.cls, ud, rarity };
        }
    }
    data = Gear_Roll(item.cls, data, rarity, rng); // (d)
    return { item.cls, data, rarity };
}

std::string GearLoot_Text(const GearDrop& d) {
    if (d.cls.empty()) return "";
    const std::string uid = ItemData::Get(d.data, "u"); if (!uid.empty() && Gear_Unique(uid)) return uid;
    const size_t u = d.cls.rfind('_'); // the class name after its last '_': weapon_sword -> "sword"
    const std::string noun = u == std::string::npos ? d.cls : d.cls.substr(u + 1);
    return std::string(Gear_RarityName(d.rarity)) + " " + ItemData::Get(d.data, "h") + " " + noun;
}

void GearContrib_Add(std::vector<GearContrib>& c, uint32_t player, float dealt) {
    if (dealt <= 0.0f) return;
    for (GearContrib& e : c)
        if (e.player == player) { e.dealt += dealt; return; }
    c.push_back({ player, dealt });
}

std::vector<uint32_t> GearContrib_Others(const std::vector<GearContrib>& c, float maxHealth, bool hasKiller, uint32_t killer) {
    std::vector<uint32_t> out;
    for (const GearContrib& e : c)
        if (!(hasKiller && e.player == killer) && e.dealt >= maxHealth * kGearContribShare) out.push_back(e.player);
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
struct LootTablesGuard { // the shipped file back after a test swaps the table through GearLoot_LoadText
    ~LootTablesGuard() { std::string e; GearLoot_Load(); Gear_LoadUniques(); }
};
// One source, chance 100 and the shipped rarity weights; `extra` carries the source's other fields.
std::string Tiny(const char* extra) {
    return std::string("source s | chance 100 | weights 1000 400 120 30 6 50\n") + extra;
}
}

// (#3352) The shipped file loads: its sources, its creatures and its pools, and a tier drops what the pool line
// with the highest tier <= it lists.
TEST(GearLoot, DefaultFileLoads) {
    LootTablesGuard guard;
    ASSERT_TRUE(GearLoot_Load());
    ASSERT_NE(GearLoot_Source("cache_small"), nullptr);
    ASSERT_NE(GearLoot_Source("cache_vault"), nullptr);
    ASSERT_NE(GearLoot_Source("cache_deep_vault"), nullptr);
    ASSERT_NE(GearLoot_Source("creature_t1"), nullptr);
    ASSERT_NE(GearLoot_Source("creature_t2"), nullptr);
    EXPECT_TRUE(GearLoot_Source("cache_deep_vault")->endgame);
    EXPECT_FALSE(GearLoot_Source("cache_small")->endgame);
    std::string id;
    EXPECT_EQ(GearLoot_CreatureTier("cave_scavenger", id), 1);
    EXPECT_EQ(id, "creature_t1");
    EXPECT_EQ(GearLoot_CreatureTier("lost_miner", id), 2);
    EXPECT_EQ(GearLoot_CreatureTier("thornback", id), -1);
    for (int tier : { 0, 1, 2, 3, 6 }) {
        const std::vector<LootPoolItem>& pool = GearLoot_Pool(tier);
        ASSERT_FALSE(pool.empty()) << "tier " << tier << " drops nothing";
        for (const LootPoolItem& it : pool)
            EXPECT_NE(Composed_Class(it.cls), nullptr) << "tier " << tier << " names an unknown class " << it.cls;
    }
    EXPECT_EQ(GearLoot_Pool(5).size(), GearLoot_Pool(3).size()) << "tier 5 rolls the pool line with the highest tier <= 5";
    for (size_t i = 0; i < GearLoot_Pool(3).size(); ++i) EXPECT_EQ(GearLoot_Pool(5)[i].cls, GearLoot_Pool(3)[i].cls);
    EXPECT_TRUE(GearLoot_Pool(-1).empty()) << "no pool line at or below tier -1";
}

// (#3352) A bad line is refused with the line it is on, and the table stays as it was.
TEST(GearLoot, LoaderRejectsBadLines) {
    LootTablesGuard guard;
    std::string error;
    EXPECT_FALSE(GearLoot_LoadText("source a | chance 10 | weights 1 2 3 4 5 6\nsource b | chance 10 | weights 1 2 3\n", error));
    EXPECT_NE(error.find("loot_rarity.txt:2"), std::string::npos) << error;
    EXPECT_FALSE(GearLoot_LoadText("creature x | source nope | tier 1\n", error)) << "a creature names an unknown source";
    EXPECT_FALSE(GearLoot_LoadText("pool 0 | nonsense flint - -\n", error)) << "a pool names an unknown class";
}

// (#3352) The odds: combat level and hard difficulty lift Rare and up only, up to the cap; a source's floor and its
// endgame flag cut the weights.
TEST(GearLoot, OddsScaleAndCaps) {
    LootTablesGuard guard;
    std::string error;
    ASSERT_TRUE(GearLoot_LoadText(Tiny("odds | per_level 2 | cap 300 | hard 125\n"), error)) << error;
    double w[6] = {};
    const LootSource s = *GearLoot_Source("s");
    GearLoot_Weights(s, LootOdds{}, w);
    EXPECT_EQ(w[0], 1000.0);
    EXPECT_EQ(w[1], 400.0);
    EXPECT_EQ(w[2], 120.0);
    EXPECT_EQ(w[3], 30.0);
    EXPECT_EQ(w[4], 6.0);
    EXPECT_EQ(w[5], 0.0) << "Ancient only from an endgame source";
    LootOdds lv50; lv50.combatLevel = 50; // 1 + 2% x 50 = x2 on Rare and up
    GearLoot_Weights(s, lv50, w);
    EXPECT_EQ(w[0], 1000.0) << "Common never changes";
    EXPECT_EQ(w[1], 400.0) << "Uncommon never changes";
    EXPECT_EQ(w[2], 240.0);
    EXPECT_EQ(w[3], 60.0);
    EXPECT_EQ(w[4], 12.0);
    EXPECT_EQ(w[5], 0.0);
    LootOdds lv1000; lv1000.combatLevel = 1000; // past the cap: x3
    GearLoot_Weights(s, lv1000, w);
    EXPECT_EQ(w[0], 1000.0);
    EXPECT_EQ(w[1], 400.0);
    EXPECT_EQ(w[2], 360.0);
    EXPECT_EQ(w[3], 90.0);
    EXPECT_EQ(w[4], 18.0);
    EXPECT_EQ(w[5], 0.0);
    lv50.difficulty = 2; // hard: x2 x 125% = x2.5 on Rare and up
    GearLoot_Weights(s, lv50, w);
    EXPECT_EQ(w[0], 1000.0);
    EXPECT_EQ(w[1], 400.0);
    EXPECT_EQ(w[2], 300.0);
    EXPECT_EQ(w[3], 75.0);
    EXPECT_EQ(w[4], 15.0);
    EXPECT_EQ(w[5], 0.0);
    ASSERT_TRUE(GearLoot_LoadText("source e | chance 100 | weights 0 0 0 0 0 50 | endgame 1\n", error)) << error;
    GearLoot_Weights(*GearLoot_Source("e"), LootOdds{}, w);
    EXPECT_EQ(w[5], 50.0) << "an endgame source drops Ancient at level 0";
    ASSERT_TRUE(GearLoot_LoadText("source s | chance 100 | weights 1000 400 120 30 6 50 | floor 3\n", error)) << error;
    GearLoot_Weights(*GearLoot_Source("s"), LootOdds{}, w);
    EXPECT_EQ(w[0], 0.0) << "the floor zeroes every weight below it";
    EXPECT_EQ(w[1], 0.0);
    EXPECT_EQ(w[2], 0.0);
}

// (#3352) The shipped weights are the odds a pick lands on: 10000 draws of cache_small stay within 2% of their
// shares, and the odds a caller passes in bend the same shares.
TEST(GearLoot, RarityDistribution) {
    LootTablesGuard guard;
    ASSERT_TRUE(GearLoot_Load());
    const LootSource* src = GearLoot_Source("cache_small");
    ASSERT_NE(src, nullptr);
    const LootOdds odds{};
    double w[6] = {};
    GearLoot_Weights(*src, odds, w);
    double sum = 0;
    for (int i = 0; i < 6; ++i) sum += w[i];
    ASSERT_GT(sum, 0.0);
    const LootOdds lifted{ 50, 1 };
    double lw[6] = {};
    GearLoot_Weights(*src, lifted, lw);
    double lsum = 0;
    for (int i = 0; i < 6; ++i) lsum += lw[i];
    ASSERT_GT(lsum, 0.0);
    int hits[6] = {};
    int liftedHits[6] = {};
    for (int i = 1; i <= 10000; ++i) { // one draw per pick: the roll is deterministic
        GearSplitMix rng(GearLoot_Seed(i, "cache_small", 0));
        hits[GearLoot_PickRarity(*src, odds, rng)]++;
        liftedHits[GearLoot_PickRarity(*src, lifted, rng)]++;
    }
    for (int i = 0; i < 6; ++i) {
        EXPECT_NEAR(hits[i] / 10000.0, w[i] / sum, 0.02) << "rarity " << i << " of cache_small";
        EXPECT_NEAR(liftedHits[i] / 10000.0, lw[i] / lsum, 0.02) << "rarity " << i << " at combat level 50";
    }
    EXPECT_EQ(hits[5], 0) << "cache_small is not endgame: it never drops Ancient";
}

TEST(GearLoot, UniqueChanceDropsThePinnedUnique) {
    LootTablesGuard guard;
    std::string error;
    const std::string T = "source u | chance 100 | weights 1000 400 120 30 6 0 | unique 100\npool 0 | weapon_sword bronze - -\n";
    auto R = [](uint64_t s) { return GearLoot_Roll("u", 0, s, "k", 0, LootOdds{}); };
    ASSERT_TRUE(Gear_LoadUniquesText("emberbrand | weapon | dmg_pct:400,atk_speed:150,add_heat:16000 | - | A\n", "")); // exactly one fitting unique: deterministic
    ASSERT_TRUE(GearLoot_LoadText(T, error)) << error;
    GearDrop d = R(12345);
    ASSERT_FALSE(d.cls.empty());
    EXPECT_EQ(ItemData::Get(d.data, "u"), "emberbrand");
    EXPECT_EQ(GearLoot_Text(d), "emberbrand");
    EXPECT_EQ(d.rarity, Gear_RarityOf(d.data));
}

TEST(GearLoot, UniquePickRandomAmongFitting) {
    LootTablesGuard guard;
    std::string error;
    const std::string T = "source u | chance 100 | weights 1000 400 120 30 6 0 | unique 100\npool 0 | weapon_sword bronze - -\n";
    auto R = [](uint64_t s) { return GearLoot_Roll("u", 0, s, "k", 0, LootOdds{}); };
    ASSERT_TRUE(Gear_LoadUniquesText("emberbrand | weapon | dmg_pct:1 | - | A\nfrostbite | weapon | dmg_pct:1 | - | B\nstormedge | weapon | dmg_pct:1 | - | C\n", ""));
    ASSERT_TRUE(GearLoot_LoadText(T, error));
    std::set<std::string> seen;
    for (uint64_t seed = 1; seed <= 300; ++seed) seen.insert(ItemData::Get(R(seed).data, "u"));
    EXPECT_EQ(seen.size(), 3u);
}

TEST(GearLoot, UniqueWithTwoMatchingKindsIsNotDoubleWeighted) {
    LootTablesGuard guard;
    std::string error;
    const std::string T = "source u | chance 100 | weights 1000 400 120 30 6 0 | unique 100\npool 0 | tool_axe bronze - -\n";
    auto R = [](uint64_t s) { return GearLoot_Roll("u", 0, s, "k", 0, LootOdds{}); };
    ASSERT_EQ(Gear_KindsOf("tool_axe").size(), 2u); // role both: weapon + tool
    ASSERT_TRUE(Gear_LoadUniquesText("dual | weapon,tool | dmg_pct:1 | - | A\nsingle | tool | dmg_pct:1 | - | B\n", ""));
    ASSERT_TRUE(GearLoot_LoadText(T, error)) << error;
    int dual = 0, single = 0;
    for (uint64_t seed = 1; seed <= 600; ++seed) {
        const std::string id = ItemData::Get(R(seed).data, "u");
        if (id == "dual") ++dual; else if (id == "single") ++single;
    }
    EXPECT_EQ(dual + single, 600);
    EXPECT_GT(dual, 240); // a fair pick is ~300 each; double-listing would give ~400 vs ~200
    EXPECT_LT(dual, 360);
}

TEST(GearLoot, SeededChestRollIsExact) {
    LootTablesGuard guard;
    std::string error;
    ASSERT_TRUE(GearLoot_LoadText(
        "source c | chance 100 | weights 0 0 0 0 1 0\n"
        "pool 1 | weapon_sword bronze - -\n", error)) << error;
    GearDrop d = GearLoot_Roll("c", 1, 42, "cache:7", 3, LootOdds{});
    EXPECT_EQ(d.cls, "weapon_sword");
    EXPECT_EQ(d.rarity, 4);
    EXPECT_EQ(Gear_RarityOf(d.data), 4);
    EXPECT_EQ(Gear_AffixesOf(d.data).size(), 4u);
    EXPECT_EQ(ItemData::Get(d.data, "h"), "bronze");

    // These literals pin the deterministic SplitMix64 affix roll for this seed, source key and player. Re-pinned in #3356 when crit_chance and crit_dmg went live.
    EXPECT_EQ(ItemData::Get(d.data, "a"), "dmg_pct:124,add_heat:3358,poise_dmg:196,stamina_cost:63");
    GearDrop d4 = GearLoot_Roll("c", 1, 42, "cache:7", 4, LootOdds{});
    EXPECT_EQ(ItemData::Get(d4.data, "a"), "stamina_cost:68,crit_dmg:225,atk_speed:56,add_energy:3925");
    EXPECT_NE(ItemData::Get(d.data, "a"), ItemData::Get(d4.data, "a"));

    EXPECT_EQ(GearLoot_Seed(1, "k", 2), GearLoot_Seed(1, "k", 2));
    EXPECT_NE(GearLoot_Seed(1, "k", 2), GearLoot_Seed(1, "k", 3));
    EXPECT_NE(GearLoot_Seed(1, "k", 2), GearLoot_Seed(2, "k", 2));
}

TEST(GearLoot, ChanceZeroAndNoPool) {
    LootTablesGuard guard;
    std::string error;
    ASSERT_TRUE(GearLoot_LoadText(
        "source zero | chance 0 | weights 1000 400 120 30 6 0\n"
        "source any | chance 100 | weights 1000 400 120 30 6 0\n"
        "pool 3 | weapon_sword bronze - -\n", error)) << error;

    for (int i = 0; i < 100; ++i)
        EXPECT_TRUE(GearLoot_Roll("zero", 1, 42, "cache:" + std::to_string(i), 0, LootOdds{}).cls.empty());
    EXPECT_TRUE(GearLoot_Roll("unknown", 1, 42, "cache:0", 0, LootOdds{}).cls.empty());
    EXPECT_TRUE(GearLoot_Roll("any", 2, 42, "cache:0", 0, LootOdds{}).cls.empty());
}

TEST(GearLoot, CreatureDropGetsARoll) {
    LootTablesGuard guard;
    ASSERT_TRUE(GearLoot_Load());
    std::string sourceId;
    ASSERT_EQ(GearLoot_CreatureTier("cave_scavenger", sourceId), 1);
    ASSERT_EQ(sourceId, "creature_t1");

    int drops = 0;
    for (int i = 0; i < 3000; ++i) {
        GearDrop d = GearLoot_Roll(sourceId, 1, 42, "kill:" + std::to_string(i), 0, LootOdds{});
        if (d.cls.empty()) continue;
        ++drops;
        EXPECT_EQ(Gear_RarityOf(d.data), d.rarity);
        EXPECT_FALSE(ItemData::Get(d.data, "h").empty());
        EXPECT_EQ(GearLoot_Text(d).rfind(Gear_RarityName(d.rarity), 0), 0u);
    }
    EXPECT_GE(drops, 3000 * 8 / 100);
    EXPECT_LE(drops, 3000 * 16 / 100);
}

TEST(GearLoot, TwoPlayersRollIndependently) {
    LootTablesGuard guard;
    ASSERT_TRUE(GearLoot_Load());
    int different = 0;
    for (int i = 0; i < 200; ++i) {
        const std::string key = "cache:" + std::to_string(i);
        const GearDrop d1 = GearLoot_Roll("cache_deep_vault", 3, 42, key, 1, LootOdds{});
        const GearDrop d2 = GearLoot_Roll("cache_deep_vault", 3, 42, key, 2, LootOdds{});
        if (d1.data != d2.data) ++different;
        EXPECT_EQ(GearLoot_Roll("cache_deep_vault", 3, 42, key, 1, LootOdds{}).data, d1.data);
    }
    EXPECT_GE(different, 150);
}

// (#3421) Contributors: damage adds up per player; the killer and anyone under the share are left out.
TEST(GearLoot, ContributorsOverTheShare) {
    std::vector<GearContrib> c;
    GearContrib_Add(c, 0, 4.0f);
    GearContrib_Add(c, 7, 9.0f);
    GearContrib_Add(c, 0, 6.0f); // 10 in all: exactly the share of 100
    GearContrib_Add(c, 8, 50.0f);
    GearContrib_Add(c, 9, 0.0f);
    EXPECT_EQ(c.size(), 3u);
    EXPECT_EQ(GearContrib_Others(c, 100.0f, true, 8), (std::vector<uint32_t>{ 0 }));
    EXPECT_EQ(GearContrib_Others(c, 100.0f, false, 0), (std::vector<uint32_t>{ 0, 8 })) << "no killer: player 0 is a contributor like any other";
    std::vector<GearContrib> solo;
    GearContrib_Add(solo, 0, 100.0f);
    EXPECT_TRUE(GearContrib_Others(solo, 100.0f, true, 0).empty()) << "single player: only the killer's own roll";
}

TEST(GearLoot, RollsRespectCountAndEligibility) {
    LootTablesGuard guard;
    ASSERT_TRUE(GearLoot_Load());
    for (const char* source : { "cache_small", "cache_vault", "cache_deep_vault", "creature_t2" }) {
        for (int tier : { 0, 1, 2, 3, 6 }) {
            for (int player : { 0, 1, 9 }) {
                for (int i = 0; i < 40; ++i) {
                    const std::string key = std::string(source) + ":" + std::to_string(i);
                    const GearDrop d = GearLoot_Roll(source, tier, 42, key, player, LootOdds{});
                    if (d.cls.empty()) continue;
                    const std::vector<GearAffix> affixes = Gear_AffixesOf(d.data);
                    EXPECT_LE(affixes.size(), (size_t)GearTune::kCount[d.rarity]);
                    const std::vector<std::string> eligible = Gear_EligibleIds(d.cls, d.data, d.rarity);
                    std::vector<std::string> seen;
                    for (const GearAffix& a : affixes) {
                        EXPECT_NE(std::find(eligible.begin(), eligible.end(), a.id), eligible.end()) << a.id;
                        EXPECT_EQ(std::find(seen.begin(), seen.end(), a.id), seen.end()) << a.id;
                        seen.push_back(a.id);
                    }
                    if (std::string(source) != "cache_deep_vault") EXPECT_LE(d.rarity, 4);
                    EXPECT_EQ(Gear_RarityOf(d.data), d.rarity);
                }
            }
        }
    }
}

TEST(Elites, DropsBump) {
    LootTablesGuard guard;
    ASSERT_TRUE(GearLoot_Load());
    const LootSource* src = GearLoot_Source("creature_t1");
    ASSERT_NE(src, nullptr);

    double w0[6] = {}, w1[6] = {};
    GearLoot_Weights(*src, LootOdds{0, 1, 0}, w0);
    GearLoot_Weights(*src, LootOdds{0, 1, 1}, w1);
    EXPECT_EQ(w1[0], 0.0) << "an elite's floor is Uncommon: no Common";
    EXPECT_EQ(w0[1], w1[1]) << "Uncommon unchanged";
    for (int i = 2; i < 6; ++i) EXPECT_DOUBLE_EQ(w1[i], w0[i] * 2.0) << "Rare+ doubled";
    EXPECT_EQ(w1[5], 0.0);

    std::string error;
    ASSERT_TRUE(GearLoot_LoadText("source f | chance 100 | weights 1000 400 120 30 6 0 | floor 0\npool 1 | weapon_sword bronze - -\nodds | elite_chance_mult 250 | elite_rare_mult 200\n", error)) << error;
    GearLoot_Weights(*GearLoot_Source("f"), LootOdds{0, 1, 1}, w1);
    EXPECT_EQ(w1[0], 0.0) << "floor 0 becomes 1 for elite";

    // Restore the shipped table for the roll tests.
    ASSERT_TRUE(GearLoot_Load());

    int drops0 = 0, drops1 = 0;
    for (int i = 0; i < 20000; ++i) {
        const std::string key = "k" + std::to_string(i);
        if (!GearLoot_Roll("creature_t1", 1, 42, key, 1, LootOdds{0, 1, 0}).cls.empty()) ++drops0;
        if (!GearLoot_Roll("creature_t1", 1, 42, key, 1, LootOdds{0, 1, 1}).cls.empty()) ++drops1;
    }
    EXPECT_GE(drops0 / 20000.0, 0.11);
    EXPECT_LE(drops0 / 20000.0, 0.13);
    EXPECT_GE(drops1 / 20000.0, 0.285);
    EXPECT_LE(drops1 / 20000.0, 0.315);

    int rare0 = 0, rare1 = 0;
    for (int i = 0; i < 5000; ++i) {
        const std::string key = "k" + std::to_string(i);
        const GearDrop d0 = GearLoot_Roll("creature_t1", 1, 42, key, 1, LootOdds{0, 1, 0});
        if (!d0.cls.empty() && d0.rarity >= 2) ++rare0;
        const GearDrop d1 = GearLoot_Roll("creature_t1", 1, 42, key, 1, LootOdds{0, 1, 1});
        if (!d1.cls.empty() && d1.rarity >= 2) ++rare1;
    }
    EXPECT_GE(rare1, rare0 * 1.8);
}

TEST(Elites, OddsKeysParse) {
    LootTablesGuard guard;
    std::string error;
    ASSERT_TRUE(GearLoot_LoadText("source s | chance 12 | weights 1000 400 120 30 6 0\npool 1 | weapon_sword bronze - -\nodds | elite_chance_mult 400 | elite_rare_mult 300\n", error)) << error;
    const LootSource* src = GearLoot_Source("s");
    ASSERT_NE(src, nullptr);

    // chance 12 -> 48 (elite_chance_mult 400)
    int drops0 = 0, drops1 = 0;
    for (int i = 0; i < 10000; ++i) {
        const std::string key = "k" + std::to_string(i);
        if (!GearLoot_Roll("s", 1, 42, key, 1, LootOdds{0, 1, 0}).cls.empty()) ++drops0;
        if (!GearLoot_Roll("s", 1, 42, key, 1, LootOdds{0, 1, 1}).cls.empty()) ++drops1;
    }
    EXPECT_NEAR(drops0 / 10000.0, 0.12, 0.02);
    EXPECT_NEAR(drops1 / 10000.0, 0.48, 0.02);

    double w0[6] = {}, w1[6] = {};
    GearLoot_Weights(*src, LootOdds{0, 1, 0}, w0);
    GearLoot_Weights(*src, LootOdds{0, 1, 1}, w1);
    for (int i = 2; i < 6; ++i) EXPECT_DOUBLE_EQ(w1[i], w0[i] * 3.0);

    EXPECT_FALSE(GearLoot_LoadText("odds | elite_chance_mult x\n", error));
    EXPECT_NE(error.find("elite_chance_mult is a percent >= 0"), std::string::npos) << error;
}
#endif // RAYLIBGAME_UNIT_TESTS
