#include "gearbench.h"
#include "composed.h"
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
int gRerollCost[6] = {0,0,0,0,0,0}; int gRaiseCost[6] = {0,0,0,0,0,0};
int gSocketCost[6] = {0,0,0,0,0,0}; // shards per socket, rarity 0..5
int gTransferCost[6] = {0,0,0,0,0,0};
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
    int rerollCost[6] = {0,0,0,0,0,0};
    int socketCost[6] = {0,0,0,0,0,0};
    int raiseCost[6] = {0,0,0,0,0,0};
    int transferCost[6] = {0,0,0,0,0,0};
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
            } else if (p[0] == "reroll") {
                if (p.size() != 3) return false; // reroll | rarity | cost
                int rar = 0;
                if (!ToInt(p[1], rar) || rar < 1 || rar > 5) return false;
                int cost = 0;
                if (!ToInt(p[2], cost) || cost < 1) return false;
                if (rerollCost[rar] != 0) return false; // no duplicate rarity
                rerollCost[rar] = cost;
            } else if (p[0] == "socket") {
                if (p.size() != 3) return false; // socket | rarity | cost (#3354): one socket on a copy of this rarity
                int rar = 0;
                if (!ToInt(p[1], rar) || rar < 0 || rar > 5) return false;
                int cost = 0;
                if (!ToInt(p[2], cost) || cost < 1) return false;
                if (socketCost[rar] != 0) return false; // no duplicate rarity
                socketCost[rar] = cost;
            } else if (p[0] == "raise") {
                if (p.size() != 3) return false; // raise | rarity | cost
                int rar = 0;
                if (!ToInt(p[1], rar) || rar < 2 || rar > 5) return false;
                int cost = 0;
                if (!ToInt(p[2], cost) || cost < 1) return false;
                if (raiseCost[rar] != 0) return false; // no duplicate rarity
                raiseCost[rar] = cost;
            } else if (p[0] == "transfer") {
                if (p.size() != 3) return false; // transfer | rarity | cost
                int rar = 0;
                if (!ToInt(p[1], rar) || rar < 1 || rar > 5) return false;
                int cost = 0;
                if (!ToInt(p[2], cost) || cost < 1) return false;
                if (transferCost[rar] != 0) return false; // no duplicate rarity
                transferCost[rar] = cost;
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
    for (int i = 0; i < 6; ++i) { gRerollCost[i] = rerollCost[i]; gSocketCost[i] = socketCost[i]; gRaiseCost[i] = raiseCost[i]; gTransferCost[i] = transferCost[i]; }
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

int GearBench_RerollCost(int rarity) {
    if (rarity < 1 || rarity > 5) return 0;
    EnsureLoaded();
    return gRerollCost[rarity];
}

int GearBench_RaiseCost(int toRarity) {
    if (toRarity < 2 || toRarity > 5) return 0;
    EnsureLoaded();
    return gRaiseCost[toRarity];
}

int GearBench_SocketCap(int rarity) {
    // (#3354) sockets a copy of this rarity may hold: one from Common to Uncommon, then two and three (docs/project/design/gear-rarity.md)
    static const int caps[] = { 1, 1, 1, 2, 3, 3 };
    if (rarity < 0 || rarity > 5) return 0;
    return caps[rarity];
}

int GearBench_SocketCost(int rarity) {
    if (rarity < 0 || rarity > 5) return 0;
    EnsureLoaded();
    return gSocketCost[rarity];
}

int GearBench_TransferCost(int rarity) {
    if (rarity < 1 || rarity > 5) return 0;
    EnsureLoaded();
    return gTransferCost[rarity];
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
    PackTable scratch;
    Inventory trial = inv.trial(scratch); trial.journal = false; trial.onAdded = nullptr; ++trial.muted;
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

GearBenchResult GearBench_Reroll(Inventory& inv, int cell, uint64_t seed) {
    GearBenchResult result;
    if (cell < 0 || cell >= Inventory::kCells) { result.error = "no such item"; return result; }
    const InvSlot& slot = inv.grid()[cell];
    if (slot.empty() || !slot.hasData()) { result.error = "no such item"; return result; }
    const std::string cls = slot.id;
    if (Gear_KindsOf(cls).empty()) { result.error = "not a gear item"; return result; }
    const std::string& data = slot.data;
    const int rarity = Gear_RarityOf(data);
    if (rarity < 1) { result.error = "a Common item has no affixes to reroll"; return result; }
    const int cost = GearBench_RerollCost(rarity);
    const std::string shard = GearBench_ShardId(rarity);
    if (inv.count(shard) < cost) {
        result.error = "needs " + std::to_string(cost) + " " + std::string(Gear_RarityName(rarity)) + " shards";
        return result;
    }
    inv.remove(shard, cost);
    GearSplitMix rng(seed);
    const std::string newData = Gear_Roll(cls, data, rarity, rng);
    inv.setInstanceData(cell, newData);
    result.ok = true;
    result.shard = shard;
    result.shards = cost;
    result.rarity = rarity;
    return result;
}

GearBenchResult GearBench_Raise(Inventory& inv, int cell, uint64_t seed) {
    GearBenchResult result;
    if (cell < 0 || cell >= Inventory::kCells) { result.error = "no such item"; return result; }
    const InvSlot& slot = inv.grid()[cell];
    if (slot.empty() || !slot.hasData()) { result.error = "no such item"; return result; }
    const std::string cls = slot.id;
    if (Gear_KindsOf(cls).empty()) { result.error = "not a gear item"; return result; }
    const std::string& data = slot.data;
    const int rarity = Gear_RarityOf(data);
    if (rarity == 0) { result.error = "a plain item has no rarity to raise"; return result; }
    if (rarity >= 5) { result.error = "already Ancient"; return result; }
    const int to = rarity + 1;
    const int cost = GearBench_RaiseCost(to);
    std::string shard = GearBench_ShardId(to);
    if (to == 5) { // (#3329) tier gate, paid in Ancient essence
        if (Gear_TierOf(cls, data) < 6) { result.error = "Ancient reforge needs a tier 6 or higher item"; return result; }
        if (cost < 1) { result.error = "Ancient needs Ancient essence"; return result; }
        shard = "ancient_essence";
    }
    if (inv.count(shard) < cost) {
        result.error = to == 5 ? "Ancient needs Ancient essence" : "needs " + std::to_string(cost) + " " + std::string(Gear_RarityName(to)) + " shards";
        return result;
    }
    inv.remove(shard, cost);
    SplitMix64 rng(seed);
    const std::vector<GearAffix> oldAffixes = Gear_AffixesOf(data);
    std::vector<GearAffix> affixes;
    affixes.reserve((size_t)std::max((int)oldAffixes.size(), GearTune::kCount[to]));
    const int tier = Gear_TierOf(cls, data);

    auto rollMilli = [&](const GearRow& row) -> int {
        const double d = rng.next();
        const double u = (double)GearTune::kFloor[to] + (double)(GearTune::kCap[to] - GearTune::kFloor[to]) * d;
        float lo = 0, hi = 0;
        Gear_Range(row, tier, lo, hi);
        const double value = (double)lo + (double)(hi - lo) * u;
        return (int)lround(value * 1000.0);
    };

    for (const GearAffix& oldAffix : oldAffixes) {
        const GearRow* row = Gear_Row(oldAffix.id);
        int milli = oldAffix.milli;
        if (row) milli = rollMilli(*row);
        affixes.push_back({ oldAffix.id, milli });
    }

    if ((int)affixes.size() < GearTune::kCount[to]) {
        std::vector<std::string> pool = Gear_EligibleIds(cls, data, to);
        std::vector<std::string> filteredPool;
        for (const std::string& id : pool) {
            bool onItem = false;
            for (const GearAffix& a : affixes) if (a.id == id) onItem = true;
            if (onItem) continue;
            const GearRow* row = Gear_Row(id);
            if (!row) continue;
            bool groupExcluded = false;
            for (const GearAffix& a : affixes) {
                const GearRow* oldRow = Gear_Row(a.id);
                if (oldRow && !row->group.empty() && row->group != "-" && oldRow->group == row->group) groupExcluded = true;
            }
            if (groupExcluded) continue;
            filteredPool.push_back(id);
        }
        pool = std::move(filteredPool);
        if (!pool.empty()) {
            const double d = rng.next();
            int totalWeight = 0;
            for (const std::string& id : pool) {
                const GearRow* row = Gear_Row(id);
                if (row) totalWeight += row->weight;
            }
            const int target = (int)(d * totalWeight);
            int cumulative = 0;
            size_t picked = pool.size() - 1;
            for (size_t j = 0; j < pool.size(); ++j) {
                const GearRow* row = Gear_Row(pool[j]);
                cumulative += row ? row->weight : 0;
                if (cumulative > target) {
                    picked = j;
                    break;
                }
            }
            const GearRow* row = Gear_Row(pool[picked]);
            int milli = 0;
            if (row) milli = rollMilli(*row);
            affixes.push_back({ pool[picked], milli });
        }
    }

    std::string entries;
    for (size_t i = 0; i < affixes.size(); ++i) {
        if (i > 0) entries += ",";
        entries += affixes[i].id + ":" + std::to_string(affixes[i].milli);
    }
    std::string newData = ItemData::Set(data, "r", std::to_string(to));
    newData = ItemData::Set(newData, "a", entries);
    inv.setInstanceData(cell, newData);
    result.ok = true;
    result.shard = shard;
    result.shards = cost;
    result.rarity = to;
    return result;
}

GearBenchResult GearBench_Socket(Inventory& inv, int cell) {
    GearBenchResult result;
    if (cell < 0 || cell >= Inventory::kCells) { result.error = "no such item"; return result; }
    const InvSlot& slot = inv.grid()[cell];
    if (slot.empty() || !slot.hasData()) { result.error = "no such item"; return result; }
    const std::string cls = slot.id;
    if (Gear_KindsOf(cls).empty()) { result.error = "not a gear item"; return result; }
    const std::string& data = slot.data;
    const ComposedStats stats = Composed_Stats(cls, data);
    if (!stats.valid) { result.error = "not a socketable item"; return result; }
    const int rarity = Gear_RarityOf(data);
    const int cur = stats.sockets;
    const int cap = GearBench_SocketCap(rarity);
    if (cur >= cap) {
        result.error = "already at the socket cap for " + std::string(Gear_RarityName(rarity));
        return result;
    }
    const int cost = GearBench_SocketCost(rarity);
    const int payR = rarity > 1 ? rarity : 1; // Common pays Uncommon shards, as the affix row does
    const std::string shard = GearBench_ShardId(payR);
    if (inv.count(shard) < cost) {
        result.error = "needs " + std::to_string(cost) + " " + std::string(Gear_RarityName(payR)) + " shards";
        return result;
    }
    inv.remove(shard, cost);
    // (#3354) the total is max(material sockets, k): k = cur + 1 raises it by one and never stacks on a material socket
    inv.setInstanceData(cell, ItemData::Set(data, "k", std::to_string(cur + 1)));
    result.ok = true;
    result.shard = shard;
    result.shards = cost;
    result.rarity = rarity;
    return result;
}

std::string GearBench_TransferError(const std::string& srcCls, const std::string& srcData, const std::string& dstCls, const std::string& dstData) {
    if (Gear_KindsOf(srcCls).empty() || Gear_KindsOf(dstCls).empty()) return "not a gear item";
    if (Gear_RarityOf(srcData) < 1 || Gear_AffixesOf(srcData).empty()) return "the source has no affixes to transfer";
    if (Gear_KindsOf(srcCls) != Gear_KindsOf(dstCls)) return "the items are not the same kind";
    if (!GearBench_IsPlain(dstCls, dstData)) return "the target must be a plain item";
    if (Gear_TierOf(dstCls, dstData) < Gear_TierOf(srcCls, srcData)) return "the target must be the same tier or higher"; // (user 2026-12-10: same tier allowed)
    return "";
}

GearBenchResult GearBench_Transfer(Inventory& inv, int srcCell, int dstCell, uint64_t seed) {
    GearBenchResult result;
    if (srcCell < 0 || srcCell >= Inventory::kCells || dstCell < 0 || dstCell >= Inventory::kCells) { result.error = "no such item"; return result; }
    const InvSlot& srcSlot = inv.grid()[srcCell];
    const InvSlot& dstSlot = inv.grid()[dstCell];
    if (srcSlot.empty() || !srcSlot.hasData() || dstSlot.empty() || !dstSlot.hasData()) { result.error = "no such item"; return result; }
    if (srcCell == dstCell) { result.error = "pick two different items"; return result; }
    const std::string srcError = GearBench_TransferError(srcSlot.id, srcSlot.data, dstSlot.id, dstSlot.data);
    if (!srcError.empty()) { result.error = srcError; return result; }
    const int rarity = Gear_RarityOf(srcSlot.data);
    const int cost = GearBench_TransferCost(rarity);
    const std::string shard = GearBench_ShardId(rarity);
    if (inv.count(shard) < cost) {
        result.error = "needs " + std::to_string(cost) + " " + std::string(Gear_RarityName(rarity)) + " shards";
        return result;
    }
    // Copy the strings out of the slots first (slots change)
    const std::string srcCls = srcSlot.id;
    const std::string srcData = srcSlot.data;
    const std::string dstCls = dstSlot.id;
    const std::string dstData = dstSlot.data;
    const int dstTier = Gear_TierOf(dstCls, dstData);
    GearSplitMix rng(seed);
    std::string entries;
    for (const GearAffix& a : Gear_AffixesOf(srcData)) {
        const double d = rng.next();
        int milli = a.milli;
        const GearRow* row = Gear_Row(a.id);
        if (row) {
            float lo = 0, hi = 0;
            Gear_Range(*row, dstTier, lo, hi);
            const double u = (double)GearTune::kFloor[rarity] + (double)(GearTune::kCap[rarity] - GearTune::kFloor[rarity]) * d;
            milli = (int)lround(((double)lo + (double)(hi - lo) * u) * 1000.0);
        }
        if (!entries.empty()) entries += ",";
        entries += a.id + ":" + std::to_string(milli);
    }
    std::string newData = ItemData::Set(dstData, "r", std::to_string(rarity));
    newData = ItemData::Set(newData, "a", entries);
    inv.remove(shard, cost);
    inv.takeInstance(srcCell);
    inv.setInstanceData(dstCell, newData);
    result.ok = true;
    result.shard = shard;
    result.shards = cost;
    result.rarity = rarity;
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

TEST(GearBench, AnInscribedFocusTakesAnAffixAndKeepsItsBook) { // (#3675)
    ASSERT_TRUE(Gear_Load());
    Inventory inv;
    inv.grid()[0] = InvSlot{ "wand", 100, 0.0f, "b=1" };
    inv.add("shard_uncommon", 50);
    const GearBenchResult r = GearBench_AddAffix(inv, 0, "focus_recharge", 7);
    ASSERT_TRUE(r.ok) << r.error;
    EXPECT_EQ(inv.grid()[0].data.compare(0, 4, "b=1;"), 0) << "the book stays first";
    EXPECT_GT(Gear_ModsOf("wand", inv.grid()[0].data).get("focus_recharge"), 0.0f);
    EXPECT_FALSE(GearBench_Socket(inv, 0).ok);
}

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

TEST(GearBench, ReforgeCosts) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    EXPECT_EQ(GearBench_RerollCost(1), 1);
    EXPECT_EQ(GearBench_RerollCost(2), 2);
    EXPECT_EQ(GearBench_RerollCost(3), 3);
    EXPECT_EQ(GearBench_RerollCost(4), 4);
    EXPECT_EQ(GearBench_RerollCost(5), 6);
    EXPECT_EQ(GearBench_RerollCost(0), 0);
    EXPECT_EQ(GearBench_RerollCost(6), 0);

    EXPECT_EQ(GearBench_RaiseCost(2), 3);
    EXPECT_EQ(GearBench_RaiseCost(3), 4);
    EXPECT_EQ(GearBench_RaiseCost(4), 6);
    EXPECT_EQ(GearBench_RaiseCost(1), 0);
    EXPECT_EQ(GearBench_RaiseCost(5), 1);

    // Test that a minimal valid text without reforge rows still works and leaves costs at 0
    const std::string minimalText = "salvage | 1 | 1 | 3\nsalvage | 2 | 2 | 5\nsalvage | 3 | 3 | 8\nsalvage | 4 | 5 | 12\nsalvage | 5 | 8 | 20\naffix | 2 | 6\n";
    EXPECT_TRUE(GearBench_LoadText(minimalText));
    EXPECT_EQ(GearBench_RerollCost(3), 0);

    EXPECT_TRUE(GearBench_LoadText(minimalText + "\nraise | 5 | 2\n"));
    EXPECT_EQ(GearBench_RaiseCost(5), 2);
    EXPECT_FALSE(GearBench_LoadText(minimalText + "\nraise | 6 | 2\n"));
    EXPECT_EQ(GearBench_RerollCost(3), 0);
}

TEST(GearBench, AncientEssenceItem) {
    UnitTest::EnsureItemDB();
    const ItemDef* def = itemDB.find("ancient_essence");
    ASSERT_NE(def, nullptr);
    EXPECT_EQ(def->name, "Ancient essence");
    EXPECT_EQ(def->kind, ItemKind::Resource);
}

TEST(GearBench, TransferCosts) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    EXPECT_EQ(GearBench_TransferCost(1), 2);
    EXPECT_EQ(GearBench_TransferCost(2), 3);
    EXPECT_EQ(GearBench_TransferCost(3), 4);
    EXPECT_EQ(GearBench_TransferCost(4), 6);
    EXPECT_EQ(GearBench_TransferCost(5), 8);
    EXPECT_EQ(GearBench_TransferCost(0), 0);
    EXPECT_EQ(GearBench_TransferCost(6), 0);

    const std::string minimalText = "salvage | 1 | 1 | 3\nsalvage | 2 | 2 | 5\nsalvage | 3 | 3 | 8\nsalvage | 4 | 5 | 12\nsalvage | 5 | 8 | 20\naffix | 2 | 6\n";
    EXPECT_TRUE(GearBench_LoadText(minimalText));
    EXPECT_EQ(GearBench_TransferCost(3), 0);

    EXPECT_FALSE(GearBench_LoadText(minimalText + "\ntransfer | 6 | 2\n"));
    EXPECT_EQ(GearBench_TransferCost(3), 0);
    EXPECT_FALSE(GearBench_LoadText(minimalText + "\ntransfer | 2 | 0\n"));
    EXPECT_EQ(GearBench_TransferCost(3), 0);
    EXPECT_FALSE(GearBench_LoadText(minimalText + "\ntransfer | 2 | 3\ntransfer | 2 | 4\n"));
    EXPECT_EQ(GearBench_TransferCost(3), 0);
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

static bool InRange(const std::string& cls, const std::string& data, int rarity) {
    const std::vector<GearAffix> affixes = Gear_AffixesOf(data);
    const int tier = Gear_TierOf(cls, data);
    for (const GearAffix& a : affixes) {
        const GearRow* row = Gear_Row(a.id);
        if (!row) return false;
        float lo = 0, hi = 0;
        Gear_Range(*row, tier, lo, hi);
        const double minV = ((double)lo + (double)(hi - lo) * GearTune::kFloor[rarity]) * 1000.0;
        const double maxV = ((double)lo + (double)(hi - lo) * GearTune::kCap[rarity]) * 1000.0;
        if (a.milli < (int)minV - 1 || a.milli > (int)maxV + 1) return false;
    }
    return true;
}

TEST(GearBench, Reroll) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string base = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
    const int cell = inv.addInstance("weapon_sword", base);
    ASSERT_GE(cell, 0);
    inv.add("shard_rare", 2);

    GearBenchResult r = GearBench_Reroll(inv, cell, 11);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(r.rarity, 2);
    EXPECT_EQ(inv.grid()[cell].data, Gear_RollForTest("weapon_sword", base, 2, 11));
    EXPECT_EQ(Gear_AffixesOf(inv.grid()[cell].data).size(), Gear_AffixesOf(base).size());
    EXPECT_TRUE(InRange("weapon_sword", inv.grid()[cell].data, 2));
    EXPECT_EQ(inv.count("shard_rare"), 0);

    Inventory inv2;
    const int cell2 = inv2.addInstance("weapon_sword", base);
    ASSERT_GE(cell2, 0);
    inv2.add("shard_rare", 2);
    GearBenchResult r2 = GearBench_Reroll(inv2, cell2, 11);
    ASSERT_TRUE(r2.ok);
    EXPECT_EQ(inv2.grid()[cell2].data, inv.grid()[cell].data);
}

TEST(GearBench, Raise) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string base = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 1, 7);
    const int cell = inv.addInstance("weapon_sword", base);
    ASSERT_GE(cell, 0);
    inv.add("shard_rare", 3);

    GearBenchResult r = GearBench_Raise(inv, cell, 11);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(r.rarity, 2);
    EXPECT_EQ(Gear_RarityOf(inv.grid()[cell].data), 2);
    EXPECT_EQ(Gear_AffixesOf(inv.grid()[cell].data).size(), 2u);
    EXPECT_EQ(Gear_AffixesOf(inv.grid()[cell].data)[0].id, Gear_AffixesOf(base)[0].id);
    EXPECT_TRUE(InRange("weapon_sword", inv.grid()[cell].data, 2));
    EXPECT_EQ(inv.count("shard_rare"), 0);

    const std::string rareData = inv.grid()[cell].data;
    r = GearBench_Raise(inv, cell, 13);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "needs 4 Epic shards");
    EXPECT_EQ(inv.grid()[cell].data, rareData);

    inv.add("shard_epic", 4);
    r = GearBench_Raise(inv, cell, 13);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(r.rarity, 3);
    EXPECT_EQ(Gear_AffixesOf(inv.grid()[cell].data).size(), 3u);

    const int mythicCell = inv.addInstance("weapon_sword", Gear_RollForTest("weapon_sword", Composed_MakeData("titanium"), 4, 7));
    ASSERT_GE(mythicCell, 0);
    r = GearBench_Raise(inv, mythicCell, 17);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Ancient needs Ancient essence");

    const int ancientCell = inv.addInstance("weapon_sword", Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 5, 7));
    ASSERT_GE(ancientCell, 0);
    r = GearBench_Raise(inv, ancientCell, 19);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "already Ancient");

    const int plainCell = inv.addInstance("weapon_sword", Composed_MakeData("bronze"));
    ASSERT_GE(plainCell, 0);
    r = GearBench_Raise(inv, plainCell, 23);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "a plain item has no rarity to raise");

    const std::string base2 = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 1, 7);
    const int cell2 = inv.addInstance("weapon_sword", base2);
    ASSERT_GE(cell2, 0);
    inv.add("shard_rare", 3);
    r = GearBench_Raise(inv, cell2, 11);
    ASSERT_TRUE(r.ok);
    const std::string firstData = inv.grid()[cell2].data;

    const int cell3 = inv.addInstance("weapon_sword", base2);
    ASSERT_GE(cell3, 0);
    inv.add("shard_rare", 3);
    r = GearBench_Raise(inv, cell3, 11);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(inv.grid()[cell3].data, firstData);
}

TEST(GearBench, RaiseToAncient) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string base = Gear_RollForTest("weapon_sword", Composed_MakeData("titanium"), 4, 7);
    ASSERT_EQ(Gear_TierOf("weapon_sword", base), 6);
    const int cell = inv.addInstance("weapon_sword", base);
    ASSERT_GE(cell, 0);
    inv.add("ancient_essence", 1);

    GearBenchResult r = GearBench_Raise(inv, cell, 11);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(r.rarity, 5);
    const std::string& data = inv.grid()[cell].data;
    EXPECT_EQ(Gear_RarityOf(data), 5);
    const std::vector<GearAffix> before = Gear_AffixesOf(base);
    const std::vector<GearAffix> after = Gear_AffixesOf(data);
    ASSERT_EQ(after.size(), before.size());
    for (size_t i = 0; i < after.size(); ++i) EXPECT_EQ(after[i].id, before[i].id);
    EXPECT_TRUE(InRange("weapon_sword", data, 5));
    EXPECT_EQ(inv.count("ancient_essence"), 0);
    EXPECT_EQ(r.shards, 1);
    EXPECT_EQ(r.shard, "ancient_essence");
}

TEST(GearBench, RaiseToAncientRefusals) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    // (a) a Mythic item with no Ancient essence at all
    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string mythic = Gear_RollForTest("weapon_sword", Composed_MakeData("titanium"), 4, 7);
    const int cell = inv.addInstance("weapon_sword", mythic);
    ASSERT_GE(cell, 0);
    GearBenchResult r = GearBench_Raise(inv, cell, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Ancient needs Ancient essence");
    EXPECT_EQ(inv.grid()[cell].data, mythic);
    EXPECT_EQ(inv.count("ancient_essence"), 0);

    // (b) the essence in hand, but the item is too low a tier to reforge
    Inventory inv2;
    UnitTest::EnsureItemDB();
    const std::string bronze = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 4, 7);
    const int bronzeCell = inv2.addInstance("weapon_sword", bronze);
    ASSERT_GE(bronzeCell, 0);
    inv2.add("ancient_essence", 2);
    r = GearBench_Raise(inv2, bronzeCell, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "Ancient reforge needs a tier 6 or higher item");
    EXPECT_EQ(inv2.grid()[bronzeCell].data, bronze);
    EXPECT_EQ(inv2.count("ancient_essence"), 2);

    // (c) a raise to Epic still wants Epic shards, not the essence
    Inventory inv3;
    UnitTest::EnsureItemDB();
    const std::string epic = Gear_RollForTest("weapon_sword", Composed_MakeData("titanium"), 3, 7);
    const int epicCell = inv3.addInstance("weapon_sword", epic);
    ASSERT_GE(epicCell, 0);
    inv3.add("ancient_essence", 2);
    r = GearBench_Raise(inv3, epicCell, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "needs 6 Mythic shards");
    EXPECT_EQ(inv3.grid()[epicCell].data, epic);
    EXPECT_EQ(inv3.count("ancient_essence"), 2);
}

TEST(GearBench, ReforgeRefused) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string rareData = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
    const int rareCell = inv.addInstance("weapon_sword", rareData);
    ASSERT_GE(rareCell, 0);

    GearBenchResult r = GearBench_Reroll(inv, rareCell, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(inv.grid()[rareCell].data, rareData);
    EXPECT_EQ(inv.count("shard_rare"), 0);

    r = GearBench_Raise(inv, rareCell, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(inv.grid()[rareCell].data, rareData);
    EXPECT_EQ(inv.count("shard_rare"), 0);

    r = GearBench_Reroll(inv, -1, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");

    r = GearBench_Reroll(inv, 999, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");

    r = GearBench_Raise(inv, -1, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");

    r = GearBench_Raise(inv, 999, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");

    const std::string common = Composed_MakeData("bronze");
    const int commonCell = inv.addInstance("weapon_sword", common);
    ASSERT_GE(commonCell, 0);
    r = GearBench_Reroll(inv, commonCell, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "a Common item has no affixes to reroll");
    EXPECT_EQ(inv.grid()[commonCell].data, common);
    EXPECT_EQ(inv.count("shard_uncommon"), 0);
}

TEST(GearBench, SocketCosts) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    EXPECT_EQ(GearBench_SocketCap(0), 1);
    EXPECT_EQ(GearBench_SocketCap(1), 1);
    EXPECT_EQ(GearBench_SocketCap(2), 1);
    EXPECT_EQ(GearBench_SocketCap(3), 2);
    EXPECT_EQ(GearBench_SocketCap(4), 3);
    EXPECT_EQ(GearBench_SocketCap(5), 3);
    EXPECT_EQ(GearBench_SocketCap(-1), 0);
    EXPECT_EQ(GearBench_SocketCap(6), 0);

    EXPECT_EQ(GearBench_SocketCost(0), 2);
    EXPECT_EQ(GearBench_SocketCost(1), 2);
    EXPECT_EQ(GearBench_SocketCost(2), 3);
    EXPECT_EQ(GearBench_SocketCost(3), 4);
    EXPECT_EQ(GearBench_SocketCost(4), 6);
    EXPECT_EQ(GearBench_SocketCost(5), 8);
    EXPECT_EQ(GearBench_SocketCost(-1), 0);
    EXPECT_EQ(GearBench_SocketCost(6), 0);

    // The salvage-and-affix-only text (no socket rows) loads and leaves every socket cost at 0
    const std::string minimalText = "salvage | 1 | 1 | 3\nsalvage | 2 | 2 | 5\nsalvage | 3 | 3 | 8\nsalvage | 4 | 5 | 12\nsalvage | 5 | 8 | 20\naffix | 2 | 6\n";
    EXPECT_TRUE(GearBench_LoadText(minimalText));
    EXPECT_EQ(GearBench_SocketCost(1), 0);
    EXPECT_EQ(GearBench_SocketCost(5), 0);

    // A duplicate socket rarity is refused and the costs stay as they were
    EXPECT_FALSE(GearBench_LoadText(minimalText + "socket | 1 | 2\nsocket | 1 | 2\n"));
    EXPECT_EQ(GearBench_SocketCost(1), 0);
    EXPECT_EQ(GearBench_SocketCost(5), 0);
}

TEST(GearBench, SocketUpToTheCap) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    // An iron head gives no sockets, so a plain copy is Common (cap 1)
    const std::string base = Composed_MakeData("iron");
    const int cell = inv.addInstance("weapon_sword", base);
    ASSERT_GE(cell, 0);
    inv.add("shard_uncommon", 4);

    GearBenchResult r = GearBench_Socket(inv, cell);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(r.shard, "shard_uncommon");
    EXPECT_EQ(r.shards, 2);
    EXPECT_EQ(inv.count("shard_uncommon"), 2);
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k", 0), 1);
    EXPECT_EQ(Composed_Stats("weapon_sword", inv.grid()[cell].data).sockets, 1);

    const std::string socketed = inv.grid()[cell].data;
    r = GearBench_Socket(inv, cell);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "already at the socket cap for Common");
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k", 0), 1);
    EXPECT_EQ(inv.count("shard_uncommon"), 2);
    EXPECT_EQ(inv.grid()[cell].data, socketed);
}

TEST(GearBench, SocketNeverStacks) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    // A steel head gives 2 sockets, so the Mythic copy (cap 3) may take exactly one bench socket
    const std::string base = ItemData::Set(Composed_MakeData("steel"), "r", "4");
    const int cell = inv.addInstance("weapon_sword", base);
    ASSERT_GE(cell, 0);
    inv.add("shard_mythic", 6);

    GearBenchResult r = GearBench_Socket(inv, cell);
    ASSERT_TRUE(r.ok);
    // (#3354) the bench writes k = cur + 1 (3 here); the sockets stay at the cap of 3 because the total is a max, not a sum
    EXPECT_EQ(Composed_Stats("weapon_sword", inv.grid()[cell].data).sockets, 3); // the cap, not 2+1+1
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k", 0), 3);
    EXPECT_EQ(inv.count("shard_mythic"), 0); // the Mythic row of the table costs 6

    r = GearBench_Socket(inv, cell);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "already at the socket cap for Mythic");
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k", 0), 3);
    EXPECT_EQ(inv.count("shard_mythic"), 0); // the refusal takes no shards
}

TEST(GearBench, SocketRefused) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string base = Composed_MakeData("iron");
    const int cell = inv.addInstance("weapon_sword", base);
    ASSERT_GE(cell, 0);

    GearBenchResult r = GearBench_Socket(inv, cell);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "needs 2 Uncommon shards");
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k", 0), 0);
    EXPECT_EQ(inv.grid()[cell].data, base);

    const std::string notComposed = ItemData::Set(Composed_MakeData("iron"), "h", "zzz_nope");
    const int otherCell = inv.addInstance("weapon_sword", notComposed);
    ASSERT_GE(otherCell, 0);
    inv.add("shard_uncommon", 4);
    r = GearBench_Socket(inv, otherCell);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "not a socketable item");
}

TEST(GearBench, SocketKeepsTheRecordKeys) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;

    Inventory inv;
    UnitTest::EnsureItemDB();
    const std::string rolled = ItemData::Set(Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 1, 7), "k", "1");
    const int cell = inv.addInstance("weapon_sword", rolled);
    ASSERT_GE(cell, 0);
    inv.add("shard_uncommon", 2);

    GearBenchResult r = GearBench_Reroll(inv, cell, 7);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k", 0), 1);

    inv.add("shard_rare", 3);
    r = GearBench_Raise(inv, cell, 11);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(ItemData::GetInt(inv.grid()[cell].data, "k", 0), 1);
}

#include <set>

TEST(GearBench, Transfer) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;
    UnitTest::EnsureItemDB();

    auto makeInventory = [](const std::string& srcData, const std::string& dstData, int* aOut, int* bOut) {
        Inventory inv;
        *aOut = inv.addInstance("weapon_sword", srcData);
        *bOut = inv.addInstance("weapon_sword", dstData);
        inv.add("shard_rare", 5);
        return inv;
    };

    const std::string src = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
    const std::string dst = Composed_MakeData("steel"); // tier 3, one tier above the tier-1 source
    int a = -1, b = -1;
    Inventory inv = makeInventory(src, dst, &a, &b);
    ASSERT_GE(a, 0);
    ASSERT_GE(b, 0);

    GearBenchResult r = GearBench_Transfer(inv, a, b, 11);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(r.rarity, 2);
    EXPECT_EQ(r.shards, 3);
    EXPECT_EQ(r.shard, "shard_rare");
    EXPECT_EQ(inv.count("shard_rare"), 2);
    EXPECT_TRUE(inv.grid()[a].empty());
    EXPECT_EQ(Gear_RarityOf(inv.grid()[b].data), 2);

    const auto srcAffixes = Gear_AffixesOf(src);
    const auto dstAffixes = Gear_AffixesOf(inv.grid()[b].data);
    ASSERT_EQ(dstAffixes.size(), srcAffixes.size());
    bool anyDifferent = false;
    for (size_t i = 0; i < srcAffixes.size(); ++i) {
        EXPECT_EQ(dstAffixes[i].id, srcAffixes[i].id);
        if (dstAffixes[i].milli != srcAffixes[i].milli) anyDifferent = true;
    }
    EXPECT_TRUE(anyDifferent);
    EXPECT_TRUE(InRange("weapon_sword", inv.grid()[b].data, 2));

    int a2 = -1, b2 = -1;
    Inventory inv2 = makeInventory(src, dst, &a2, &b2);
    ASSERT_GE(a2, 0);
    ASSERT_GE(b2, 0);
    ASSERT_TRUE(GearBench_Transfer(inv2, a2, b2, 11).ok);
    EXPECT_EQ(inv2.grid()[b2].data, inv.grid()[b].data);

    std::set<std::string> distinct;
    for (uint64_t seed = 1; seed <= 8; ++seed) {
        int ax = -1, bx = -1;
        Inventory invx = makeInventory(src, dst, &ax, &bx);
        ASSERT_GE(ax, 0);
        ASSERT_GE(bx, 0);
        ASSERT_TRUE(GearBench_Transfer(invx, ax, bx, seed).ok);
        distinct.insert(invx.grid()[bx].data);
    }
    EXPECT_GE(distinct.size(), 2u);
}

TEST(GearBench, TransferRefused) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(GearBench_Load());
    GearBenchTablesGuard g;
    UnitTest::EnsureItemDB();

    const std::string src = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);

    Inventory inv;
    const int a = inv.addInstance("weapon_sword", src);
    const int sameTierB = inv.addInstance("weapon_sword", Composed_MakeData("bronze"));
    inv.add("shard_rare", 5);
    GearBenchResult r = GearBench_Transfer(inv, a, sameTierB, 11);
    EXPECT_TRUE(r.ok) << r.error << " (a plain copy of the same tier may take the affixes: user 2026-12-10)";
    EXPECT_EQ(inv.findInstance("weapon_sword", src), -1) << "the source copy is used up";
    EXPECT_EQ(inv.count("shard_rare"), 5 - GearBench_TransferCost(2));

    const std::string ironSrc = Gear_RollForTest("weapon_sword", Composed_MakeData("iron"), 2, 7);
    inv = Inventory();
    const int ironA = inv.addInstance("weapon_sword", ironSrc);
    const int lowerTierB = inv.addInstance("weapon_sword", Composed_MakeData("bronze"));
    inv.add("shard_rare", 5);
    r = GearBench_Transfer(inv, ironA, lowerTierB, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "the target must be the same tier or higher");
    EXPECT_EQ(inv.grid()[ironA].data, ironSrc);
    EXPECT_EQ(inv.grid()[lowerTierB].data, Composed_MakeData("bronze"));
    EXPECT_EQ(inv.count("shard_rare"), 5);

    inv = Inventory();
    const std::string pickSrc = Gear_RollForTest("tool_pickaxe", Composed_MakeData("bronze"), 2, 7); // a tool; the target is a weapon
    ASSERT_FALSE(Gear_AffixesOf(pickSrc).empty());
    const int chestA = inv.addInstance("tool_pickaxe", pickSrc);
    const int swordB = inv.addInstance("weapon_sword", Composed_MakeData("iron"));
    inv.add("shard_rare", 5);
    r = GearBench_Transfer(inv, chestA, swordB, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "the items are not the same kind");
    EXPECT_EQ(inv.grid()[chestA].data, pickSrc);
    EXPECT_EQ(inv.grid()[swordB].data, Composed_MakeData("iron"));
    EXPECT_EQ(inv.count("shard_rare"), 5);

    inv = Inventory();
    const std::string nonPlainSrc = Gear_RollForTest("weapon_sword", Composed_MakeData("iron"), 1, 5);
    const int nonPlainA = inv.addInstance("weapon_sword", nonPlainSrc);
    const int nonPlainB = inv.addInstance("weapon_sword", nonPlainSrc);
    inv.add("shard_rare", 5);
    r = GearBench_Transfer(inv, nonPlainA, nonPlainB, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "the target must be a plain item");
    EXPECT_EQ(inv.grid()[nonPlainA].data, nonPlainSrc);
    EXPECT_EQ(inv.grid()[nonPlainB].data, nonPlainSrc);
    EXPECT_EQ(inv.count("shard_rare"), 5);

    inv = Inventory();
    const std::string plainSrc = Composed_MakeData("bronze");
    const int plainA = inv.addInstance("weapon_sword", plainSrc);
    const int plainB = inv.addInstance("weapon_sword", Composed_MakeData("iron"));
    inv.add("shard_rare", 5);
    r = GearBench_Transfer(inv, plainA, plainB, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "the source has no affixes to transfer");
    EXPECT_EQ(inv.grid()[plainA].data, plainSrc);
    EXPECT_EQ(inv.grid()[plainB].data, Composed_MakeData("iron"));
    EXPECT_EQ(inv.count("shard_rare"), 5);

    inv = Inventory();
    const int noShardA = inv.addInstance("weapon_sword", src);
    const int noShardB = inv.addInstance("weapon_sword", Composed_MakeData("iron"));
    r = GearBench_Transfer(inv, noShardA, noShardB, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "needs 3 Rare shards");
    EXPECT_EQ(inv.grid()[noShardA].data, src);
    EXPECT_EQ(inv.grid()[noShardB].data, Composed_MakeData("iron"));
    EXPECT_EQ(inv.count("shard_rare"), 0);

    inv = Inventory();
    const int sameA = inv.addInstance("weapon_sword", src);
    inv.add("shard_rare", 5);
    r = GearBench_Transfer(inv, sameA, sameA, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "pick two different items");
    EXPECT_EQ(inv.grid()[sameA].data, src);
    EXPECT_EQ(inv.count("shard_rare"), 5);

    r = GearBench_Transfer(inv, -1, sameA, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
    r = GearBench_Transfer(inv, 999, sameA, 11);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.error, "no such item");
}
#endif
