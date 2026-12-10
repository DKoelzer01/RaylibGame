#include "gearbench.h"
#include "gear.h"
#include "itemdata.h"
#include "inventory.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cctype>
#include <fstream>
#include <sstream>
#include <climits>

namespace {
// The bench tables (resources/data/gear_bench.txt). Loaded once from the data file, or swapped by a test.
struct SalvageRow { int rarity; int y0, y7; };
std::vector<SalvageRow> gSalvage;
int gAffixC0 = 0, gAffixC7 = 0;
bool gLoaded = false;

std::string Trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && isspace((unsigned char)s[a])) ++a;
    while (b > a && isspace((unsigned char)s[b - 1])) --b;
    return s.substr(a, b - a);
}
std::vector<std::string> Split(const std::string& s, char ch) {
    std::vector<std::string> out; std::string cur;
    for (char c : s) { if (c == ch) { out.push_back(Trim(cur)); cur.clear(); } else cur += c; }
    out.push_back(Trim(cur));
    return out;
}
bool ToInt(const std::string& v, int& out) {
    char* end = nullptr;
    errno = 0;
    const long long n = strtoll(v.c_str(), &end, 10);
    if (!end || end == v.c_str() || *end != '\0' || errno == ERANGE) return false;
    if (n < (long long)INT_MIN || n > (long long)INT_MAX) return false;
    out = (int)n;
    return true;
}
void EnsureLoaded() { if (!gLoaded) GearBench_Load(); }
} // namespace

bool GearBench_LoadText(const std::string& text) {
    std::vector<SalvageRow> salvage;
    int affixC0 = 0, affixC7 = 0;
    bool hasAffix = false;
    {
        std::istringstream in(text);
        std::string line;
        while (std::getline(in, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.empty()) continue;
            if (p[0] == "salvage") {
                if (p.size() != 4) return false; // salvage | rarity | y0 | y7
                int n = 0;
                if (!ToInt(p[1], n) || n < 1 || n > 5) return false;
                const int rarity = n;
                for (const SalvageRow& s : salvage) if (s.rarity == rarity) return false;
                if (!ToInt(p[2], n)) return false;
                const int y0 = (int)n;
                if (!ToInt(p[3], n)) return false;
                const int y7 = (int)n;
                if (y0 < 0 || y7 < 0) return false;
                salvage.push_back({ rarity, y0, y7 });
            } else if (p[0] == "affix") {
                if (p.size() != 3) return false; // affix | c0 | c7
                int n = 0;
                if (!ToInt(p[1], n)) return false;
                affixC0 = (int)n;
                if (!ToInt(p[2], n)) return false;
                affixC7 = (int)n;
                if (affixC0 < 1 || affixC7 < 1) return false;
                hasAffix = true;
            } else {
                return false; // unknown row type
            }
        }
    }
    // Every rarity 1..5 must have a salvage row
    for (int r = 1; r <= 5; ++r) {
        bool found = false;
        for (const SalvageRow& s : salvage) if (s.rarity == r) { found = true; break; }
        if (!found) return false;
    }
    if (!hasAffix) return false;
    gSalvage = std::move(salvage);
    gAffixC0 = affixC0;
    gAffixC7 = affixC7;
    gLoaded = true;
    return true;
}

bool GearBench_Load(const char* path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    return GearBench_LoadText(ss.str());
}

const char* GearBench_ShardId(int rarity) {
    static const char* ids[] = { "", "shard_uncommon", "shard_rare", "shard_epic", "shard_mythic", "shard_ancient" };
    if (rarity < 1 || rarity > 5) return "";
    return ids[rarity];
}

int GearBench_SalvageYield(int rarity, int tier) {
    if (rarity < 1 || rarity > 5) return 0;
    EnsureLoaded();
    int y0 = 0, y7 = 0;
    for (const SalvageRow& s : gSalvage) if (s.rarity == rarity) { y0 = s.y0; y7 = s.y7; break; }
    const int t = std::clamp(tier, 0, 7);
    return (int)lround((double)y0 + (double)(y7 - y0) * t / 7.0);
}

int GearBench_AffixCost(int tier) {
    EnsureLoaded();
    const int t = std::clamp(tier, 0, 7);
    return (int)lround((double)gAffixC0 + (double)(gAffixC7 - gAffixC0) * t / 7.0);
}

bool GearBench_IsPlain(const std::string& cls, const std::string& data) {
    if (Gear_KindsOf(cls).empty()) return false;
    return Gear_RarityOf(data) == 0 && Gear_AffixesOf(data).empty();
}
namespace {
// SplitMix64 PRNG for deterministic bench affix rolls.
struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    double next() {
        state += 0x9E3779B97F4A7C15ULL;
        uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        z ^= z >> 31;
        return (double)(z >> 11) * (1.0 / 9007199254740992.0);
    }
};
} // namespace

std::vector<std::string> GearBench_Eligible(const std::string& cls, const std::string& data) {
    if (!GearBench_IsPlain(cls, data)) return {};
    return Gear_EligibleIds(cls, data, 1);
}

GearBenchResult GearBench_Salvage(Inventory& inv, int cell) {
    GearBenchResult result;
    if (cell < 0 || cell >= Inventory::kCells) { result.error = "no such item"; return result; }
    const InvSlot& slot = inv.grid()[cell];
    if (slot.empty() || !slot.hasData()) { result.error = "no such item"; return result; }
    const std::string cls = slot.id;
    if (Gear_KindsOf(cls).empty()) { result.error = "not a gear item"; return result; }
    const std::string& data = slot.data;
    const int rarity = Gear_RarityOf(data);
    if (rarity < 1) { result.error = "nothing to salvage from a Common item"; return result; }
    const int n = GearBench_SalvageYield(rarity, Gear_TierOf(cls, data));
    const std::string shard = GearBench_ShardId(rarity);
    Inventory trial = inv; trial.journal = false; trial.onAdded = nullptr; ++trial.muted;
    trial.takeInstance(cell);
    if (trial.addAmount(shard, n) > 0.0) { result.error = "no room for the shards"; return result; }
    inv.takeInstance(cell);
    inv.add(shard, n);
    result.ok = true;
    result.shard = shard;
    result.shards = n;
    return result;
}

GearBenchResult GearBench_AddAffix(Inventory& inv, int cell, const std::string& affixId, uint64_t seed) {
    GearBenchResult result;
    if (cell < 0 || cell >= Inventory::kCells) { result.error = "no such item"; return result; }
    const InvSlot& slot = inv.grid()[cell];
    if (slot.empty() || !slot.hasData()) { result.error = "no such item"; return result; }
    const std::string cls = slot.id;
    if (Gear_KindsOf(cls).empty()) { result.error = "not a gear item"; return result; }
    const std::string& data = slot.data;
    if (!GearBench_IsPlain(cls, data)) { result.error = "only a plain item can take a bench affix"; return result; }
    const std::vector<std::string> eligible = GearBench_Eligible(cls, data);
    bool found = false;
    for (const std::string& id : eligible) if (id == affixId) { found = true; break; }
    if (!found) { result.error = "that affix does not fit this item"; return result; }
    const int tier = Gear_TierOf(cls, data);
    const int cost = GearBench_AffixCost(tier);
    if (inv.count("shard_uncommon") < cost) {
        result.error = "needs " + std::to_string(cost) + " Uncommon shards";
        return result;
    }
    inv.remove("shard_uncommon", cost);
    // Roll the affix value (GUESS: the item becomes Uncommon, the yields and the cost are GUESS (#3353))
    SplitMix64 rng(seed);
    const double r = rng.next();
    const float lo_f = GearTune::kFloor[1];
    const float hi_f = GearTune::kCap[1];
    const double u = (double)lo_f + (double)(hi_f - lo_f) * r;
    const GearRow* row = Gear_Row(affixId);
    float lo = 0, hi = 0;
    if (row) Gear_Range(*row, tier, lo, hi);
    const double value = (double)lo + (double)(hi - lo) * u;
    const int milli = (int)lround(value * 1000.0);
    std::string newData = ItemData::Set(data, "r", "1");
    newData = ItemData::Set(newData, "a", affixId + ":" + std::to_string(milli));
    inv.setInstanceData(cell, newData);
    result.ok = true;
    result.shard = "shard_uncommon";
    result.shards = cost;
    result.affix = affixId;
    result.milli = milli;
    return result;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3353): gear bench salvage and chosen affixes ----
#include "unit_helpers.h"
#include "composed.h"
#include "gear.h"
#include "itemdata.h"
#include "inventory.h"

namespace {
struct GearBenchTablesGuard { // the default tables back after a test swaps them through GearBench_LoadText
    ~GearBenchTablesGuard() { GearBench_Load(); }
};
} // namespace

TEST(GearBench, SalvageYield) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    EXPECT_STREQ(GearBench_ShardId(1), "shard_uncommon");
    EXPECT_STREQ(GearBench_ShardId(2), "shard_rare");
    EXPECT_STREQ(GearBench_ShardId(3), "shard_epic");
    EXPECT_STREQ(GearBench_ShardId(4), "shard_mythic");
    EXPECT_STREQ(GearBench_ShardId(5), "shard_ancient");
    EXPECT_STREQ(GearBench_ShardId(0), "");
    EXPECT_STREQ(GearBench_ShardId(6), "");

    EXPECT_EQ(GearBench_SalvageYield(0, 3), 0);
    EXPECT_EQ(GearBench_SalvageYield(1, 0), 1);
    EXPECT_EQ(GearBench_SalvageYield(2, 0), 2);
    EXPECT_EQ(GearBench_SalvageYield(3, 0), 3);
    EXPECT_EQ(GearBench_SalvageYield(4, 0), 5);
    EXPECT_EQ(GearBench_SalvageYield(5, 0), 8);

    EXPECT_EQ(GearBench_SalvageYield(1, 7), 3);
    EXPECT_EQ(GearBench_SalvageYield(2, 7), 5);
    EXPECT_EQ(GearBench_SalvageYield(3, 7), 8);
    EXPECT_EQ(GearBench_SalvageYield(4, 7), 12);
    EXPECT_EQ(GearBench_SalvageYield(5, 7), 20);

    EXPECT_EQ(GearBench_SalvageYield(1, 1), 1);
    EXPECT_EQ(GearBench_SalvageYield(2, 1), 2);
    EXPECT_EQ(GearBench_SalvageYield(3, 1), 4);
    EXPECT_EQ(GearBench_SalvageYield(4, 1), 6);
    EXPECT_EQ(GearBench_SalvageYield(5, 1), 10);

    EXPECT_EQ(GearBench_SalvageYield(1, 9), 3);
    EXPECT_EQ(GearBench_SalvageYield(2, 9), 5);
    EXPECT_EQ(GearBench_SalvageYield(3, 9), 8);
    EXPECT_EQ(GearBench_SalvageYield(4, 9), 12);
    EXPECT_EQ(GearBench_SalvageYield(5, 9), 20);
}

TEST(GearBench, AffixCost) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    EXPECT_EQ(GearBench_AffixCost(0), 2);
    EXPECT_EQ(GearBench_AffixCost(1), 3);
    EXPECT_EQ(GearBench_AffixCost(3), 4);
    EXPECT_EQ(GearBench_AffixCost(7), 6);
}

TEST(GearBench, Eligible) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    const std::string sword = Composed_MakeData("bronze");
    const std::vector<std::string> swordEligible = GearBench_Eligible("weapon_sword", sword);
    EXPECT_TRUE(std::find(swordEligible.begin(), swordEligible.end(), "dmg_pct") != swordEligible.end());
    EXPECT_TRUE(std::find(swordEligible.begin(), swordEligible.end(), "durability") != swordEligible.end());
    EXPECT_TRUE(std::find(swordEligible.begin(), swordEligible.end(), "res_slash") == swordEligible.end());
    EXPECT_TRUE(std::find(swordEligible.begin(), swordEligible.end(), "leech") == swordEligible.end()) << "leech minr 2";

    const std::string chest = Composed_MakeData("bronze", "fibre", "bronze");
    const std::vector<std::string> chestEligible = GearBench_Eligible("armour_chest", chest);
    EXPECT_TRUE(std::find(chestEligible.begin(), chestEligible.end(), "res_slash") != chestEligible.end());
    EXPECT_TRUE(std::find(chestEligible.begin(), chestEligible.end(), "flat_armour") != chestEligible.end());
    EXPECT_TRUE(std::find(chestEligible.begin(), chestEligible.end(), "dmg_pct") == chestEligible.end());
    EXPECT_TRUE(std::find(chestEligible.begin(), chestEligible.end(), "res_all") == chestEligible.end()) << "res_all minr 3";

    const std::string rareSword = ItemData::Set(sword, "r", "1");
    EXPECT_TRUE(GearBench_Eligible("weapon_sword", rareSword).empty());
    EXPECT_FALSE(GearBench_IsPlain("weapon_sword", rareSword));

    const std::string affixedSword = ItemData::Set(sword, "a", "dmg_pct:100");
    EXPECT_TRUE(GearBench_Eligible("weapon_sword", affixedSword).empty());
    EXPECT_FALSE(GearBench_IsPlain("weapon_sword", affixedSword));

    EXPECT_FALSE(GearBench_IsPlain("stone", sword));
}

TEST(GearBench, Salvage) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string sword = Composed_MakeData("bronze");
    const int rareCell = inv.addInstance("weapon_sword", ItemData::Set(sword, "r", "2"));
    ASSERT_GE(rareCell, 0);
    GearBenchResult r = GearBench_Salvage(inv, rareCell);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.shard, "shard_rare");
    EXPECT_EQ(r.shards, 2);
    EXPECT_TRUE(inv.grid()[rareCell].empty());
    EXPECT_EQ(inv.count("shard_rare"), 2);

    const int uncommonCell = inv.addInstance("weapon_sword", ItemData::Set(sword, "r", "1"));
    ASSERT_GE(uncommonCell, 0);
    r = GearBench_Salvage(inv, uncommonCell);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.shard, "shard_uncommon");
    EXPECT_EQ(r.shards, 1);
    EXPECT_TRUE(inv.grid()[uncommonCell].empty());
    EXPECT_EQ(inv.count("shard_uncommon"), 1);

    const int commonCell = inv.addInstance("weapon_sword", sword);
    ASSERT_GE(commonCell, 0);
    r = GearBench_Salvage(inv, commonCell);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "nothing to salvage from a Common item");
    EXPECT_EQ(inv.grid()[commonCell].id, "weapon_sword");
    EXPECT_EQ(inv.grid()[commonCell].data, sword);

    r = GearBench_Salvage(inv, 999);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
    r = GearBench_Salvage(inv, -1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
}

TEST(GearBench, SalvageNeedsRoom) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string sword = Composed_MakeData("bronze");
    const std::string rareSword = ItemData::Set(sword, "r", "2");
    const int tmp = inv.addInstance("weapon_sword", rareSword);
    ASSERT_GE(tmp, 0);
    inv.grid()[Inventory::kOffHand] = inv.takeInstance(tmp);
    while (inv.addInstance("weapon_sword", sword) >= 0) {}
    GearBenchResult r = GearBench_Salvage(inv, Inventory::kOffHand);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no room for the shards");
    EXPECT_EQ(inv.grid()[Inventory::kOffHand].id, "weapon_sword");
    EXPECT_EQ(inv.grid()[Inventory::kOffHand].data, rareSword);
    EXPECT_EQ(inv.count("shard_rare"), 0);
}

TEST(GearBench, LoadTextRejectsBadNumbers) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    const std::string good = "salvage|1|1|3\nsalvage|2|2|5\nsalvage|3|3|8\nsalvage|4|5|12\nsalvage|5|8|20\naffix|2|6\n";
    EXPECT_TRUE(GearBench_LoadText(good));
    EXPECT_FALSE(GearBench_LoadText("salvage|1|1|3\nsalvage|2|2|5\nsalvage|3|3|8\nsalvage|4|5|12\nsalvage|5|8|20\naffix|0|6\n"));
    EXPECT_EQ(GearBench_AffixCost(0), 2);
    EXPECT_FALSE(GearBench_LoadText("salvage|1|1|3\nsalvage|2|2|5\nsalvage|3|3|8\nsalvage|4|5|12\nsalvage|5|8|20\naffix|2|-1\n"));
    EXPECT_EQ(GearBench_AffixCost(0), 2);
    EXPECT_FALSE(GearBench_LoadText("salvage|1|-1|3\nsalvage|2|2|5\nsalvage|3|3|8\nsalvage|4|5|12\nsalvage|5|8|20\naffix|2|6\n"));
    EXPECT_EQ(GearBench_AffixCost(0), 2);
    EXPECT_FALSE(GearBench_LoadText("salvage|1|99999999999|3\nsalvage|2|2|5\nsalvage|3|3|8\nsalvage|4|5|12\nsalvage|5|8|20\naffix|2|6\n"));
    EXPECT_EQ(GearBench_AffixCost(0), 2);
}

TEST(GearBench, AddAffix) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string sword = Composed_MakeData("bronze");
    const int cell = inv.addInstance("weapon_sword", sword);
    ASSERT_GE(cell, 0);
    inv.add("shard_uncommon", 2);

    GearBenchResult r = GearBench_AddAffix(inv, cell, "dmg_pct", 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "needs 3 Uncommon shards");
    EXPECT_EQ(inv.grid()[cell].data, sword);
    EXPECT_EQ(inv.count("shard_uncommon"), 2);

    inv.add("shard_uncommon", 3);
    r = GearBench_AddAffix(inv, cell, "dmg_pct", 1);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(inv.count("shard_uncommon"), 2);
    const std::string firstData = inv.grid()[cell].data;
    EXPECT_EQ(Gear_RarityOf(firstData), 1);
    const std::vector<GearAffix> affixes = Gear_AffixesOf(firstData);
    ASSERT_EQ(affixes.size(), 1u);
    EXPECT_EQ(affixes[0].id, "dmg_pct");
    EXPECT_GE(affixes[0].milli, 79);
    EXPECT_LE(affixes[0].milli, 111);

    inv.add("shard_uncommon", 3);
    const int cell2 = inv.addInstance("weapon_sword", sword);
    ASSERT_GE(cell2, 0);
    r = GearBench_AddAffix(inv, cell2, "dmg_pct", 1);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(inv.grid()[cell2].data, firstData);

    inv.add("shard_uncommon", 3);
    const int cell3 = inv.addInstance("weapon_sword", sword);
    ASSERT_GE(cell3, 0);
    r = GearBench_AddAffix(inv, cell3, "dmg_pct", 7);
    ASSERT_TRUE(r.ok);
    const std::vector<GearAffix> affixes3 = Gear_AffixesOf(inv.grid()[cell3].data);
    ASSERT_EQ(affixes3.size(), 1u);
    EXPECT_EQ(affixes3[0].id, "dmg_pct");

    inv.add("shard_uncommon", 10);
    const int shardsBefore = inv.count("shard_uncommon");
    const int cell4 = inv.addInstance("weapon_sword", sword);
    ASSERT_GE(cell4, 0);
    r = GearBench_AddAffix(inv, cell4, "res_slash", 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(inv.grid()[cell4].data, sword);
    EXPECT_EQ(inv.count("shard_uncommon"), shardsBefore);

    r = GearBench_AddAffix(inv, cell, "durability", 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(inv.grid()[cell].data, firstData);
    EXPECT_EQ(inv.count("shard_uncommon"), shardsBefore);

    r = GearBench_AddAffix(inv, cell4, "no_such_affix", 1);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(inv.grid()[cell4].data, sword);
    EXPECT_EQ(inv.count("shard_uncommon"), shardsBefore);
}

TEST(GearBench, RoundTrip) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string sword = Composed_MakeData("bronze");
    const int cell = inv.addInstance("weapon_sword", sword);
    ASSERT_GE(cell, 0);
    inv.add("shard_uncommon", 10);
    const GearBenchResult r = GearBench_AddAffix(inv, cell, "dmg_pct", 1);
    ASSERT_TRUE(r.ok);
    const std::string data = inv.grid()[cell].data;

    Inventory fresh;
    const int freshCell = fresh.addInstance("weapon_sword", data);
    ASSERT_GE(freshCell, 0);
    EXPECT_EQ(fresh.grid()[freshCell].data, data);
    const std::vector<GearAffix> affixes = Gear_AffixesOf(fresh.grid()[freshCell].data);
    ASSERT_EQ(affixes.size(), 1u);
    EXPECT_EQ(affixes[0].id, "dmg_pct");
    EXPECT_EQ(affixes[0].milli, r.milli);
}
#endif
