#include "gearloot.h"
#include "composed.h"
#include "itemdata.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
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
        const std::string& word = f[0];
        if (word == "source") {
            // source <id> | chance <0-100> | weights a b c d e f | floor <0-5> | endgame <0|1>
            if (f.size() < 3) return bad("source <id> | chance <0-100> | weights a b c d e f | floor <0-5> | endgame <0|1>");
            LootSource s;
            s.id = f[1];
            if (s.id.empty()) return bad("source needs an id");
            long n = 0;
            std::istringstream chance(f[2]);
            std::string key;
            if (!(chance >> key >> n) || key != "chance" || n < 0 || n > 100) return bad("chance is a percent 0-100");
            s.chance = (int)n;
            if (f.size() < 4) return bad("source needs 6 rarity weights");
            std::istringstream weights(f[3]);
            for (int i = 0; i < 6; ++i) {
                long w = 0;
                if (!(weights >> w) || w < 0) return bad("weights are 6 integers >= 0");
                s.w[i] = (double)w;
            }
            long extra = 0;
            if (weights >> extra) return bad("weights are 6 integers >= 0");
            for (size_t i = 4; i < f.size(); ++i) {
                std::istringstream field(f[i]);
                std::string k;
                long v = 0;
                if (!(field >> k >> v)) return bad("floor <0-5> | endgame <0|1>");
                if (k == "floor") {
                    if (v < 0 || v > 5) return bad("floor is 0-5");
                    s.floor = (int)v;
                } else if (k == "endgame") {
                    if (v != 0 && v != 1) return bad("endgame is 0 or 1");
                    s.endgame = v == 1;
                } else return bad("unknown field '" + k + "'");
            }
            for (const LootSource& o : p.sources) if (o.id == s.id) return bad("source '" + s.id + "' is used twice");
            p.sources.push_back(s);
        } else if (word == "creature") {
            // creature <species> | source <id> | tier <n>
            if (f.size() != 3) return bad("creature <species> | source <id> | tier <n>");
            std::istringstream src(f[1]), tier(f[2]);
            std::string sk, tk, srcId;
            long n = 0;
            if (!(src >> sk >> srcId) || sk != "source" || srcId.empty()) return bad("creature <species> | source <id> | tier <n>");
            if (!(tier >> tk >> n) || tk != "tier" || n < 0) return bad("tier is a number >= 0");
            const std::string species = f[0];
            bool known = false;
            for (const LootSource& s : p.sources) if (s.id == srcId) known = true;
            if (!known) return bad("creature '" + species + "' names unknown source '" + srcId + "'");
            p.creatures[species] = { srcId, (int)n };
        } else if (word == "pool") {
            // pool <tier 0-20> | <cls> <head> <handle> <binding> | ...
            if (f.size() < 2) return bad("pool <tier 0-20> | <cls> <head> <handle> <binding> | ...");
            long n = 0;
            if (!ToInt(f[0], n) || n < 0 || n > 20) return bad("tier is 0-20");
            std::vector<LootPoolItem>& items = p.pool[(int)n];
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream item(f[i]);
                LootPoolItem it;
                if (!(item >> it.cls >> it.head >> it.handle >> it.binding)) return bad("an entry is '<cls> <head> <handle> <binding>'");
                if (Composed_Class(it.cls) == nullptr) return bad("unknown class '" + it.cls + "'");
                if (it.handle == "-") it.handle.clear(); // '-' means the head's default handle
                if (it.binding == "-") it.binding.clear();
                items.push_back(it);
            }
        } else if (word == "odds") {
            // odds | per_level <pct> | cap <pct> | hard <pct>
            if (f.size() != 4) return bad("odds | per_level <pct> | cap <pct> | hard <pct>");
            long v = 0;
            std::istringstream per(f[1]), cap(f[2]), hard(f[3]);
            std::string k;
            if (!(per >> k >> v) || k != "per_level" || v < 0) return bad("odds | per_level <pct> | cap <pct> | hard <pct>");
            p.perLevelPct = (int)v;
            if (!(cap >> k >> v) || k != "cap" || v < 0) return bad("odds | per_level <pct> | cap <pct> | hard <pct>");
            p.capPct = (int)v;
            if (!(hard >> k >> v) || k != "hard" || v < 0) return bad("odds | per_level <pct> | cap <pct> | hard <pct>");
            p.hardPct = (int)v;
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
    const auto it = st.pool.lower_bound(tier); // the pool line with the highest tier <= tier
    if (it == st.pool.begin() || std::next(it) == st.pool.end()) return empty;
    auto best = it;
    --best;
    if (best->first > tier) return empty;
    return best->second;
}

void GearLoot_Weights(const LootSource& s, const LootOdds& o, double out[6]) {
    for (int i = 0; i < 6; ++i) out[i] = s.w[i];
    for (int i = 0; i < s.floor; ++i) out[i] = 0; // the floor: nothing rarer than the source's own floor drops
    if (!s.endgame) out[5] = 0; // Ancient only from endgame sources
    // Rare and up: the player's combat level lifts them, up to the cap; hard difficulty lifts them further.
    EnsureLoaded();
    const double m = std::min(st.capPct / 100.0, 1 + st.perLevelPct / 100.0 * o.combatLevel)
                   * (o.difficulty == 2 ? st.hardPct / 100.0 : 1.0);
    for (int i = 2; i < 6; ++i) out[i] *= m;
}

int GearLoot_PickRarity(const LootSource& s, const LootOdds& o, GearRng& rng) {
    double w[6] = {};
    GearLoot_Weights(s, o, w);
    double sum = 0;
    for (int i = 0; i < 6; ++i) sum += w[i];
    if (sum <= 0) return std::clamp(s.floor, 0, 5); // nothing to draw: the floor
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
    GearSplitMix rng(GearLoot_Seed(worldSeed, sourceKey, player));
    if (rng.next() * 100.0 >= src->chance) return {}; // (a) the source's chance: most rolls carry nothing
    const std::vector<LootPoolItem>& pool = GearLoot_Pool(tier);
    if (pool.empty()) return {}; // (b) this tier drops nothing yet
    const LootPoolItem& item = pool[std::min(pool.size() - 1, (size_t)(rng.next() * pool.size()))];
    const int rarity = GearLoot_PickRarity(*src, odds, rng); // (c)
    std::string data = Composed_MakeData(item.head, item.handle, item.binding);
    data = Gear_Roll(item.cls, data, rarity, rng); // (d)
    return { item.cls, data, rarity };
}

std::string GearLoot_Text(const GearDrop& d) {
    if (d.cls.empty()) return "";
    const size_t u = d.cls.rfind('_'); // the class name after its last '_': weapon_sword -> "sword"
    const std::string noun = u == std::string::npos ? d.cls : d.cls.substr(u + 1);
    return std::string(Gear_RarityName(d.rarity)) + " " + ItemData::Get(d.data, "h") + " " + noun;
}
