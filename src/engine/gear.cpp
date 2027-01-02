#include "gear.h"
#include "composed.h"
#include "itemdata.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <fstream>
#include <set>
#include <sstream>

float GearMods::get(const std::string& id) const {
    const auto it = v.find(id);
    return it == v.end() ? 0.0f : it->second;
}

const char* Gear_RarityName(int rarity) {
    if (rarity < 0) rarity = 0;
    if (rarity >= GearTune::kRarities) rarity = GearTune::kRarities - 1;
    static const char* names[GearTune::kRarities] = { "Common", "Uncommon", "Rare", "Epic", "Mythic", "Ancient" };
    return names[rarity];
}

unsigned Gear_RarityColour(int rarity) {
    if (rarity < 0) rarity = 0;
    if (rarity >= GearTune::kRarities) rarity = GearTune::kRarities - 1;
    return GearTune::kColour[rarity];
}

int Gear_RarityOf(const std::string& data) {
    const std::string v = ItemData::Get(data, "r");
    if (v.empty()) return 0;
    char* end = nullptr;
    const long n = strtol(v.c_str(), &end, 10);
    if (!end || *end != '\0' || n < 0 || n >= GearTune::kRarities) return 0;
    return (int)n;
}

std::vector<GearAffix> Gear_AffixesOf(const std::string& data) {
    std::vector<GearAffix> out;
    const std::string v = ItemData::Get(data, "a");
    std::vector<std::string> seen;
    size_t pos = 0;
    while (pos <= v.size()) {
        const size_t comma = v.find(',', pos);
        const std::string entry = v.substr(pos, comma == std::string::npos ? std::string::npos : comma - pos);
        const size_t colon = entry.find(':');
        if (colon != std::string::npos && entry.find(':', colon + 1) == std::string::npos) {
            const std::string id = entry.substr(0, colon);
            const std::string number = entry.substr(colon + 1);
            bool duplicate = false;
            for (const std::string& old : seen) if (old == id) duplicate = true;
            if (!id.empty() && !number.empty() && !duplicate) {
                char* end = nullptr;
                // 64-bit on purpose: `long` is 32-bit on Windows, 64-bit on Linux, so a value past 2^31 must not depend on it
                const long long milli = strtoll(number.c_str(), &end, 10);
                if (end && *end == '\0' && milli >= 0) {
                    // clamp instead of rejecting, so a huge roll still reads as the biggest sane value
                    out.push_back({ id, (int)std::min<long long>(milli, INT_MAX) });
                    seen.push_back(id);
                }
            }
        }
        if (comma == std::string::npos) break;
        pos = comma + 1;
    }
    return out;
}

namespace {
// The affix table (resources/data/affixes.txt, file order is the roll's tie-break) and the tier of each part material
// (resources/data/gear_tiers.txt). Loaded once from the data files, or swapped by a test through Gear_LoadText.
std::vector<GearRow> gRows;
std::map<std::string, int> gTiers;
bool gLoaded = false;
std::vector<GearUnique> gUniques;
std::vector<GearSetDef> gSets;
bool gUniquesLoaded = false;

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
// A whole integer: strtol leaves `*end == '\0'`, so "10kg" is no integer.
bool ToInt(const std::string& v, long& out) {
    char* end = nullptr;
    const long n = strtol(v.c_str(), &end, 10);
    if (!end || end == v.c_str() || *end != '\0') return false;
    out = n;
    return true;
}
// A whole number: strtof leaves `*end == '\0'`, so "0.05x" is no number.
bool ToFloat(const std::string& v, float& out) {
    char* end = nullptr;
    const float f = strtof(v.c_str(), &end);
    if (!end || end == v.c_str() || *end != '\0') return false;
    out = f;
    return true;
}
// A kind a row may name: which class of item it lands on.
bool IsKind(const std::string& k) {
    static const char* kinds[] = { "weapon", "tool", "armour", "head", "chest", "legs", "feet", "shield", "ranged", "focus" };
    for (const char* k2 : kinds) if (k == k2) return true;
    return false;
}
static bool ParseMods(const std::string& s, std::vector<GearAffix>& out) {
    const auto entries = Split(s, ',');
    if (entries.empty()) return false;
    std::set<std::string> seen;
    for (const std::string& entry : entries) {
        const size_t colon = entry.find(':');
        if (colon == std::string::npos || entry.find(':', colon + 1) != std::string::npos) return false;
        const std::string id = entry.substr(0, colon);
        if (id.empty() || id.size() > 24) return false;
        for (char c : id) if (!islower((unsigned char)c) && !isdigit((unsigned char)c) && c != '_') return false;
        const std::string number = entry.substr(colon + 1);
        if (number.empty()) return false;
        char* end = nullptr;
        const long long milli = strtoll(number.c_str(), &end, 10);
        if (!end || *end != '\0' || milli < 0) return false;
        if (seen.count(id)) return false;
        seen.insert(id);
        out.push_back({ id, (int)std::min<long long>(milli, INT_MAX) });
    }
    return !out.empty();
}
void EnsureLoaded() { if (!gLoaded) Gear_Load(); }
}

bool Gear_LoadText(const std::string& affixText, const std::string& tierText) {
    std::vector<GearRow> rows;
    std::map<std::string, int> tiers;
    {
        std::istringstream in(affixText);
        std::string line;
        while (std::getline(in, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.size() != 10 && p.size() != 11) return false; // id | kinds | group | minr | weight | live | scale | t0 lo-hi | t7 lo-hi | text | minTier (optional)
            GearRow r;
            r.id = p[0];
            if (r.id.empty() || r.id.size() > 24) return false;
            for (char c : r.id) if (!islower((unsigned char)c) && c != '_') return false; // [a-z_]+, ASCII only
            for (const GearRow& o : rows) if (o.id == r.id) return false;                  // one row per id
            const auto kinds = Split(p[1], ',');
            for (const std::string& k : kinds) { if (k.empty() || !IsKind(k)) return false; r.kinds.push_back(k); }
            if (r.kinds.empty()) return false; // kinds empty
            r.group = p[2]; // as written, '-' too
            long n = 0;
            if (!ToInt(p[3], n) || n < 0 || n > 5) return false; // min rarity
            r.minRarity = (int)n;
            if (!ToInt(p[4], n) || n <= 0) return false;         // roll weight
            r.weight = (int)n;
            if (!ToInt(p[5], n) || (n != 0 && n != 1)) return false; // live: 0 or 1
            r.live = n == 1;
            if (!ToFloat(p[6], r.scale) || !(r.scale > 0.0f)) return false;
            // A range is 'lo-hi' at the first '-': both halves fully parsed, lo >= 0 and lo <= hi.
            for (int t = 0; t < 2; ++t) {
                const std::string range = t == 0 ? p[7] : p[8];
                const size_t dash = range.find('-');
                if (dash == std::string::npos) return false;
                float lo = 0, hi = 0;
                if (!ToFloat(range.substr(0, dash), lo) || !ToFloat(range.substr(dash + 1), hi)) return false;
                if (lo < 0.0f || lo > hi) return false;
                if (t == 0) { r.lo0 = lo; r.hi0 = hi; } else { r.lo7 = lo; r.hi7 = hi; }
            }
            r.text = p[9]; // the file's own text column holds '|'-free text
            if (r.text.empty()) return false;
            if (p.size() == 11) { // optional minTier: gate the roll to this material tier and above
                if (!ToInt(p[10], n) || n < 0 || n > 7) return false;
                r.minTier = (int)n;
            }
            rows.push_back(r);
        }
    }
    {
        std::istringstream in(tierText);
        std::string line;
        while (std::getline(in, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.size() != 2) return false; // material | tier
            long n = 0;
            if (!ToInt(p[1], n) || n < 0 || n > 7) return false; // the factory ladder T0..T7
            tiers[p[0]] = (int)n;
        }
    }
    gRows = std::move(rows); // every line was good: swap the tables in
    gTiers = std::move(tiers);
    gLoaded = true;
    return true;
}

bool Gear_Load(const char* affixes, const char* tiers) {
    std::string affixText, tierText;
    {
        std::ifstream f(affixes, std::ios::binary);
        if (!f) return false;
        std::stringstream ss; ss << f.rdbuf();
        affixText = ss.str();
    }
    {
        std::ifstream f(tiers, std::ios::binary);
        if (!f) return false;
        std::stringstream ss; ss << f.rdbuf();
        tierText = ss.str();
    }
    return Gear_LoadText(affixText, tierText);
}

bool Gear_LoadUniquesText(const std::string& uniquesText, const std::string& setsText) {
    gUniquesLoaded = true;
    std::vector<GearUnique> uniques;
    std::vector<GearSetDef> sets;
    // Parse uniques lines: id | kinds | mods | set | text
    {
        std::istringstream in(uniquesText);
        std::string line;
        while (std::getline(in, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.size() != 5) return false; // id | kinds | mods | set | text
            GearUnique u;
            u.id = p[0];
            if (u.id.empty() || u.id.size() > 24) return false;
            for (char c : u.id) if (!islower((unsigned char)c) && !isdigit((unsigned char)c) && c != '_') return false;
            for (const GearUnique& o : uniques) if (o.id == u.id) return false;
            const auto kinds = Split(p[1], ',');
            for (const std::string& k : kinds) { if (k.empty() || !IsKind(k)) return false; u.kinds.push_back(k); }
            if (u.kinds.empty()) return false;
            if (!ParseMods(p[2], u.mods)) return false;
            u.setId = p[3];
            if (u.setId != "-") {
                if (u.setId.empty() || u.setId.size() > 24) return false;
                for (char c : u.setId) if (!islower((unsigned char)c) && !isdigit((unsigned char)c) && c != '_') return false;
            }
            u.text = p[4];
            if (u.text.empty()) return false;
            uniques.push_back(u);
        }
    }
    // Parse sets lines: id | pieces | b2 | b3 | b4
    {
        std::istringstream in(setsText);
        std::string line;
        while (std::getline(in, line)) {
            line = Trim(line);
            if (line.empty() || line[0] == '#') continue;
            const auto p = Split(line, '|');
            if (p.size() != 5) return false; // id | pieces | b2 | b3 | b4
            GearSetDef s;
            s.id = p[0];
            if (s.id.empty() || s.id.size() > 24) return false;
            for (char c : s.id) if (!islower((unsigned char)c) && !isdigit((unsigned char)c) && c != '_') return false;
            for (const GearSetDef& o : sets) if (o.id == s.id) return false;
            long n = 0;
            if (!ToInt(p[1], n) || n < 2 || n > 4) return false;
            s.pieces = (int)n;
            for (int t = 0; t < 3; ++t) {
                const int threshold = t + 2; // 2, 3, 4
                if (threshold <= s.pieces) {
                    if (!ParseMods(p[t + 2], s.bonus[t])) return false;
                } else {
                    if (p[t + 2] != "-") return false;
                }
            }
            sets.push_back(s);
        }
    }
    gUniques = std::move(uniques);
    gSets = std::move(sets);
    return true;
}

bool Gear_LoadUniques(const char* uniques, const char* sets) {
    gUniquesLoaded = true;
    std::string uniquesText, setsText;
    {
        std::ifstream f(uniques, std::ios::binary);
        if (!f) return false;
        std::stringstream ss; ss << f.rdbuf();
        uniquesText = ss.str();
    }
    {
        std::ifstream f(sets, std::ios::binary);
        if (!f) return false;
        std::stringstream ss; ss << f.rdbuf();
        setsText = ss.str();
    }
    return Gear_LoadUniquesText(uniquesText, setsText);
}

namespace { void EnsureUniquesLoaded() { if (!gUniquesLoaded) Gear_LoadUniques(); } }

const GearUnique* Gear_Unique(const std::string& id) {
    EnsureUniquesLoaded();
    for (const GearUnique& u : gUniques) if (u.id == id) return &u;
    return nullptr;
}
const GearUnique* Gear_UniqueOf(const std::string& data) {
    const std::string id = ItemData::Get(data, "u");
    if (id.empty()) return nullptr;
    EnsureUniquesLoaded();
    return Gear_Unique(id);
}
const std::vector<GearUnique>& Gear_Uniques() { EnsureUniquesLoaded(); return gUniques; }
const GearSetDef* Gear_Set(const std::string& id) {
    EnsureUniquesLoaded();
    for (const GearSetDef& s : gSets) if (s.id == id) return &s;
    return nullptr;
}
const std::vector<GearSetDef>& Gear_Sets() { EnsureUniquesLoaded(); return gSets; }

const std::vector<GearRow>& Gear_Rows() { EnsureLoaded(); return gRows; }
const GearRow* Gear_Row(const std::string& id) {
    EnsureLoaded();
    for (const GearRow& r : gRows) if (r.id == id) return &r;
    return nullptr;
}
int Gear_TierOfMaterial(const std::string& material) {
    EnsureLoaded();
    const auto it = gTiers.find(material);
    return it == gTiers.end() ? 0 : it->second;
}
int Gear_TierOf(const std::string& cls, const std::string& data) {
    (void)cls;
    return Gear_TierOfMaterial(ItemData::Get(data, "h"));
}

void Gear_Range(const GearRow& r, int tier, float& lo, float& hi) {
    const int t = std::clamp(tier, 0, 7);
    const float f = t / 7.0f; // the fraction of the ladder the tier sits at
    lo = r.lo0 + (r.lo7 - r.lo0) * f;
    hi = r.hi0 + (r.hi7 - r.hi0) * f;
}

std::vector<std::string> Gear_KindsOf(const std::string& cls) {
    if (cls == "ranged") return { "ranged" }; // (#3386) the pseudo-class of a launcher copy (bow, sling): affix rows of kind `ranged`
    // (#3675) The spell foci (resources/data/foci.txt, a space table) are plain items, not composed classes.
    if (cls == "wand" || cls == "staff" || cls == "scepter") return { "focus" };
    std::vector<std::string> out;
    const ComposedClass* c = Composed_Class(cls);
    if (!c) return out;
    if (c->role == "weapon") out.push_back("weapon");
    else if (c->role == "tool") out.push_back("tool");
    else if (c->role == "both") { out.push_back("weapon"); out.push_back("tool"); }
    else if (c->role == "armour") { // armour plus its slot: armour_chest -> chest
        out.push_back("armour");
        const std::string prefix = "armour_";
        out.push_back(cls.compare(0, prefix.size(), prefix) == 0 ? cls.substr(prefix.size()) : cls);
    }
    return out;
}

std::vector<std::string> Gear_EligibleIds(const std::string& cls, const std::string& data, int rarity) {
    std::vector<std::string> out;
    const std::vector<std::string> kinds = Gear_KindsOf(cls);
    for (const GearRow& r : Gear_Rows()) { // file order: the roll's tie-break
        if (!r.live || r.minRarity > rarity || r.minTier > Gear_TierOf(cls, data)) continue;
        bool mine = false;
        for (const std::string& k : r.kinds)
            for (const std::string& want : kinds) if (k == want) mine = true;
        if (mine) out.push_back(r.id);
    }
    return out;
}

namespace {
// Effective milli-value for an affix on a given class/row, clamped and slot-scaled.
double EffectiveMilli(const std::string& cls, const GearRow& row, int milli) {
    double v = (double)milli;
    const double cap = (double)std::max(row.hi0, row.hi7) * 1000.0 * (double)GearTune::kMaxOver;
    v = std::clamp(v, 0.0, cap);
    // Armour affixes scale by slot share (user ruling #2479)
    const std::string prefix = "armour_";
    if (cls.compare(0, prefix.size(), prefix) == 0) {
        const std::string slot = cls.substr(prefix.size());
        if (slot == "head" || slot == "chest" || slot == "legs" || slot == "feet") {
            const int idx = (slot == "head") ? 0 : (slot == "chest") ? 1 : (slot == "legs") ? 2 : 3;
            const bool scaleIt = (row.id == "flat_armour" || row.id.compare(0, 4, "res_") == 0);
            if (scaleIt) v *= (double)GearTune::kSlotShare[idx];
        }
    }
    return v;
}

bool Fits(const std::string& cls, const GearRow& row) {
    const std::vector<std::string> kinds = Gear_KindsOf(cls);
    for (const std::string& k : row.kinds)
        for (const std::string& want : kinds)
            if (k == want) return true;
    return false;
}
} // namespace

GearMods Gear_ModsOf(const std::string& cls, const std::string& data) {
    GearMods mods;
    const std::vector<GearAffix> affixes = Gear_AffixesOf(data);
    for (const GearAffix& a : affixes) {
        const GearRow* row = Gear_Row(a.id);
        if (!row || !row->live || !Fits(cls, *row)) continue;
        mods.v[a.id] += (float)(EffectiveMilli(cls, *row, a.milli) / 1000.0);
    }
    if (const GearUnique* u = Gear_UniqueOf(data)) { // (#3357) fixed mods, unscaled
        for (const GearAffix& m : u->mods) mods.v[m.id] += m.milli / 1000.0f;
    }
    return mods;
}

std::string Gear_FormatValue(const GearRow& r, int milli) {
    const double x = (double)milli / 1000.0 * (double)r.scale;
    char buf[64];
    snprintf(buf, sizeof(buf), "%.1f", x);
    // Strip trailing '.0'
    std::string s(buf);
    if (s.size() >= 2 && s.substr(s.size() - 2) == ".0")
        s.erase(s.size() - 2);
    // Replace '{v}' in row text
    std::string result = r.text;
    const size_t pos = result.find("{v}");
    if (pos != std::string::npos)
        result = result.substr(0, pos) + s + result.substr(pos + 3);
    return result;
}

GearLine Gear_HeaderLine(const std::string& name, const std::string& data) {
    GearLine line;
    const int rarity = Gear_RarityOf(data);
    if (const GearUnique* u = Gear_UniqueOf(data)) { // (#3357) a unique names itself in the header
        line.text = name + "  (" + u->id + ")";
        line.rgb = Gear_RarityColour(rarity); // the record keeps its rarity colour
        return line;
    }
    if (rarity > 0) {
        line.text = name + "  (" + Gear_RarityName(rarity) + ")";
        line.rgb = Gear_RarityColour(rarity);
    }
    return line;
}

std::vector<GearLine> Gear_AffixLines(const std::string& cls, const std::string& data, bool active) {
    std::vector<GearLine> lines;
    const std::vector<GearAffix> affixes = Gear_AffixesOf(data);
    const int rarity = Gear_RarityOf(data);
    if (const GearUnique* u = Gear_UniqueOf(data)) { // (#3357) a unique shows its fixed mods, unscaled
        for (const GearAffix& m : u->mods) {
            const GearRow* row = Gear_Row(m.id);
            if (!row) continue;
            GearLine line;
            line.text = Gear_FormatValue(*row, m.milli); // raw milli: no EffectiveMilli, no slot share
            line.rgb = active ? Gear_RarityColour(rarity) : GearTune::kInactiveColour;
            if (!active) line.text += " (inactive: worn out)";
            lines.push_back(line);
        }
        return lines;
    }
    for (const GearAffix& a : affixes) {
        const GearRow* row = Gear_Row(a.id);
        if (!row || !row->live || !Fits(cls, *row)) continue;
        const double eff = EffectiveMilli(cls, *row, a.milli);
        GearLine line;
        line.text = Gear_FormatValue(*row, (int)lround(eff));
        line.rgb = Gear_RarityColour(rarity);
        if (!active) {
            line.text += " (inactive: worn out)";
            line.rgb = GearTune::kInactiveColour;
        }
        lines.push_back(line);
    }
    return lines;
}

// ---- Gear_Roll and Gear_RollForTest ----

std::string Gear_Roll(const std::string& cls, const std::string& data, int rarity, GearRng& rng) {
    rarity = std::clamp(rarity, 0, 5);
    if (rarity == 0) return data; // rarity 0 returns data unchanged (no r key)

    std::vector<std::string> pool = Gear_EligibleIds(cls, data, rarity);
    std::vector<std::string> affixList;

    const int count = GearTune::kCount[rarity];
    for (int i = 0; i < count && !pool.empty(); ++i) {
        // Pick a row by weight
        const double d = rng.next();
        int total = 0;
        for (const std::string& id : pool) {
            const GearRow* row = Gear_Row(id);
            if (row) total += row->weight;
        }
        const int target = (int)(d * total);
        int cumulative = 0;
        size_t picked = pool.size() - 1; // default to last row
        for (size_t j = 0; j < pool.size(); ++j) {
            const GearRow* row = Gear_Row(pool[j]);
            cumulative += row ? row->weight : 0;
            if (cumulative > target) {
                picked = j;
                break;
            }
        }

        // Compute value
        const double r = rng.next();
        const float lo_f = GearTune::kFloor[rarity];
        const float hi_f = GearTune::kCap[rarity];
        const double u = (double)lo_f + (double)(hi_f - lo_f) * r;
        const GearRow* pickedRow = Gear_Row(pool[picked]);
        float lo = 0, hi = 0;
        if (pickedRow) Gear_Range(*pickedRow, Gear_TierOf(cls, data), lo, hi);
        const double value = (double)lo + (double)(hi - lo) * u;
        const int milli = (int)lround(value * 1000.0);

        // Append id:milli
        affixList.push_back(pool[picked] + ":" + std::to_string(milli));

        // Erase the picked row and every row with the same group (unless group is "-")
        const std::string pickedGroup = pickedRow ? pickedRow->group : std::string();
        std::vector<std::string> newPool;
        for (size_t j = 0; j < pool.size(); ++j) {
            if (j == picked) continue;
            if (pickedGroup != "-") {
                const GearRow* row = Gear_Row(pool[j]);
                if (row && row->group == pickedGroup) continue;
            }
            newPool.push_back(pool[j]);
        }
        pool = std::move(newPool);
    }

    // Join affix list with ','
    std::string list;
    for (size_t i = 0; i < affixList.size(); ++i) {
        if (i > 0) list += ",";
        list += affixList[i];
    }

    std::string result = ItemData::Set(data, "r", std::to_string(rarity));
    result = ItemData::Set(result, "a", list);
    return result;
}

// SplitMix64 PRNG for deterministic test rolls.
double GearSplitMix::next() {
    state += 0x9E3779B97F4A7C15ULL;
    uint64_t z = state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    return (double)(z >> 11) * (1.0 / 9007199254740992.0);
}

std::string Gear_RollForTest(const std::string& cls, const std::string& data, int rarity, uint64_t seed) {
    GearSplitMix rng(seed);
    return Gear_Roll(cls, data, rarity, rng);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3351): rarity and affixes of an item copy ----
#include "unit_helpers.h"

TEST(Gear, RarityKeys) {
    EXPECT_EQ(Gear_RarityOf(""), 0);
    EXPECT_EQ(Gear_RarityOf("r=2"), 2);
    EXPECT_EQ(Gear_RarityOf("q=100;r=5"), 5);
    EXPECT_EQ(Gear_RarityOf("r=9"), 0);
    EXPECT_EQ(Gear_RarityOf("r=x"), 0);
    EXPECT_EQ(Gear_RarityOf("r=-1"), 0);
}

TEST(Gear, AffixesReadSafely) {
    const std::vector<GearAffix> affixes = Gear_AffixesOf("a=dmg_pct:111,bogus:5,durability:x,dmg_pct:50");
    ASSERT_EQ(affixes.size(), 2u);
    EXPECT_EQ(affixes[0].id, "dmg_pct");
    EXPECT_EQ(affixes[0].milli, 111);
    EXPECT_EQ(affixes[1].id, "bogus");
    EXPECT_EQ(affixes[1].milli, 5);
    EXPECT_TRUE(Gear_AffixesOf("").empty());
    EXPECT_TRUE(Gear_AffixesOf("a=:5,x:,y:-3,z").empty());
}

TEST(Gear, AffixValueClamps) {
    const std::vector<GearAffix> huge = Gear_AffixesOf("a=dmg_pct:99999999999");
    ASSERT_EQ(huge.size(), 1u);
    EXPECT_EQ(huge[0].id, "dmg_pct");
    EXPECT_EQ(huge[0].milli, 2147483647);
    EXPECT_TRUE(Gear_AffixesOf("a=dmg_pct:-5").empty());
    EXPECT_TRUE(Gear_AffixesOf("a=dmg_pct:12x").empty());
    const std::vector<GearAffix> maxInt = Gear_AffixesOf("a=dmg_pct:2147483647");
    ASSERT_EQ(maxInt.size(), 1u);
    EXPECT_EQ(maxInt[0].milli, 2147483647);
}

TEST(Gear, RarityNamesAndColours) {
    const char* names[] = { "Common", "Uncommon", "Rare", "Epic", "Mythic", "Ancient" };
    unsigned colours[] = { 0xAAAAAA, 0x5AC85A, 0x508CF0, 0xAA5ADC, 0xF09628, 0xE63C3C };
    for (int i = 0; i < GearTune::kRarities; ++i) {
        EXPECT_STREQ(Gear_RarityName(i), names[i]);
        EXPECT_EQ(Gear_RarityColour(i), colours[i]);
    }
    EXPECT_STREQ(Gear_RarityName(9), names[5]);
    EXPECT_EQ(Gear_RarityColour(9), colours[5]);
    EXPECT_STREQ(Gear_RarityName(-1), names[0]);
    EXPECT_EQ(Gear_RarityColour(-1), colours[0]);
    int sum = 0;
    for (int i = 0; i < GearTune::kRarities; ++i) sum += GearTune::kCount[i];
    EXPECT_EQ(sum, 0 + 1 + 2 + 3 + 4 + 4);
}

namespace {
struct GearTablesGuard { // the default tables back after a test swaps them through Gear_LoadText
    ~GearTablesGuard() { Gear_Load(); }
};
}

TEST(Gear, DefaultFilesLoad) {
    ASSERT_TRUE(Composed_Load());
    GearTablesGuard g;
    ASSERT_TRUE(Gear_Load());
    const std::vector<GearRow>& rows = Gear_Rows();
    ASSERT_EQ(rows.size(), 56u);
    int live = 0;
    for (size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].live) ++live;
        EXPECT_LE(rows[i].lo0, rows[i].hi0) << rows[i].id;
        EXPECT_LE(rows[i].lo7, rows[i].hi7) << rows[i].id;
        for (size_t j = i + 1; j < rows.size(); ++j) EXPECT_NE(rows[i].id, rows[j].id) << "ids are unique";
    }
    EXPECT_EQ(live, 25);
    EXPECT_EQ(rows.back().id, "durability") << "durability stays last: file order is the roll's tie-break";
    ASSERT_NE(Gear_Row("res_all"), nullptr);
    EXPECT_EQ(Gear_Row("res_all")->minRarity, 3);
    ASSERT_NE(Gear_Row("leech"), nullptr);
    EXPECT_EQ(Gear_Row("leech")->minRarity, 2);
    // A bad line leaves the tables as they were: no half-swapped table.
    EXPECT_FALSE(Gear_LoadText("x | weapon | - | 0 | 10 | 1 | 1 | 2-1 | 1-2 | t\n", ""));
    EXPECT_EQ(Gear_Rows().size(), 56u);
    EXPECT_FALSE(Gear_LoadText("x | weapon | - | 0 | 10 | 1 | 1 | 2-1 | 1-2\n", "")) << "nine columns";
    EXPECT_FALSE(Gear_LoadText("x | weapon | - | 0 | 10 | 1 | 1 | 2-1 | 1-2 | t\nx | weapon | - | 0 | 10 | 1 | 1 | 2-1 | 1-2 | t\n", "")) << "one row per id";
    EXPECT_EQ(Gear_Rows().size(), 56u) << "the rejected rows left the table alone";
    // A valid row with no tier rows swaps the tables in.
    EXPECT_TRUE(Gear_LoadText("x | weapon | - | 0 | 10 | 1 | 1 | 1-2 | 1-2 | t\n", "")) << "no tier rows is fine";
    EXPECT_EQ(Gear_Rows().size(), 1u) << "the good row replaced the table";
}

TEST(Gear, FocusKind) { // (#3675)
    GearTablesGuard g;
    ASSERT_TRUE(Gear_Load());
    const std::vector<std::string> want = { "focus_delay", "focus_recharge" };
    for (const char* id : { "wand", "staff", "scepter" }) EXPECT_EQ(Gear_EligibleIds(id, "b=1", 1), want) << id;
    EXPECT_FLOAT_EQ(Gear_ModsOf("wand", "b=1;r=1;a=focus_delay:80").get("focus_delay"), 0.08f);
    EXPECT_EQ(Gear_ModsOf("weapon_sword", "r=1;a=focus_delay:80").get("focus_delay"), 0.0f);
}

TEST(Gear, Tiers) {
    ASSERT_TRUE(Composed_Load());
    EXPECT_EQ(Gear_TierOf("weapon_sword", Composed_MakeData("bronze")), 1);
    EXPECT_EQ(Gear_TierOf("weapon_sword", Composed_MakeData("steel")), 3);
    EXPECT_EQ(Gear_TierOf("weapon_sword", Composed_MakeData("titanium")), 6);
    EXPECT_EQ(Gear_TierOf("armour_chest", Composed_MakeData("leather", "fibre", "leather")), 0);
    EXPECT_EQ(Gear_TierOfMaterial("unobtainium"), 0) << "an unknown material is the lowest tier";
}

TEST(Gear, RangeInterpolates) {
    const GearRow* r = Gear_Row("dmg_pct");
    ASSERT_NE(r, nullptr);
    float lo = 0, hi = 0;
    Gear_Range(*r, 0, lo, hi);
    EXPECT_NEAR(lo, 0.05f, 1e-5f);
    EXPECT_NEAR(hi, 0.10f, 1e-5f);
    Gear_Range(*r, 7, lo, hi);
    EXPECT_NEAR(lo, 0.25f, 1e-5f);
    EXPECT_NEAR(hi, 0.40f, 1e-5f);
    Gear_Range(*r, 1, lo, hi); // a seventh of the way up the ladder
    EXPECT_NEAR(lo, 0.0785714f, 1e-5f);
    EXPECT_NEAR(hi, 0.1428571f, 1e-5f);
    Gear_Range(*r, 3, lo, hi);
    EXPECT_NEAR(lo, 0.1357143f, 1e-5f);
    EXPECT_NEAR(hi, 0.2285714f, 1e-5f);
}

TEST(Gear, EligibleByKindAndRarity) {
    ASSERT_TRUE(Composed_Load());
    const std::vector<std::string> sword = { "dmg_pct", "add_heat", "add_cold", "add_energy", "atk_speed", "crit_chance", "crit_dmg", "poise_dmg", "stamina_cost", "durability" };
    EXPECT_EQ(Gear_EligibleIds("weapon_sword", Composed_MakeData("bronze"), 2), sword);
    const std::vector<std::string> chest = { "flat_armour", "res_blunt", "res_slash", "res_pierce", "res_heat", "res_cold", "res_energy", "depth_heat", "lighter", "gas_filter", "cold_share", "durability" };
    EXPECT_EQ(Gear_EligibleIds("armour_chest", Composed_MakeData("bronze", "fibre", "bronze"), 2), chest);
    const std::vector<std::string> chest3 = { "flat_armour", "res_blunt", "res_slash", "res_pierce", "res_heat", "res_cold", "res_energy", "res_all", "depth_heat", "lighter", "gas_filter", "cold_share", "durability" };
    EXPECT_EQ(Gear_EligibleIds("armour_chest", Composed_MakeData("bronze", "fibre", "bronze"), 3), chest3);
    EXPECT_EQ(Gear_EligibleIds("tool_pickaxe", Composed_MakeData("bronze"), 2), std::vector<std::string>{ "durability" });
    EXPECT_EQ(Gear_EligibleIds("tool_axe", Composed_MakeData("bronze"), 2), sword) << "an axe is a weapon and a tool";
}

TEST(Gear, VacuumSealNeedsEpicAndSteel) {
    ASSERT_TRUE(Composed_Load());
    GearTablesGuard g;
    ASSERT_TRUE(Gear_Load());
    const GearRow* r = Gear_Row("vacuum_seal");
    ASSERT_NE(r, nullptr);
    EXPECT_EQ(r->minRarity, 3);
    EXPECT_EQ(r->minTier, 3);
    const std::string bronze = Composed_MakeData("bronze", "fibre", "bronze"); // tier 1
    std::vector<std::string> ids = Gear_EligibleIds("armour_chest", bronze, 3);
    EXPECT_EQ(std::find(ids.begin(), ids.end(), "vacuum_seal"), ids.end());
    ids = Gear_EligibleIds("armour_chest", bronze, 4);
    EXPECT_EQ(std::find(ids.begin(), ids.end(), "vacuum_seal"), ids.end());
    const std::string steel = Composed_MakeData("steel", "fibre", "steel"); // tier 3
    ids = Gear_EligibleIds("armour_chest", steel, 2);
    EXPECT_EQ(std::find(ids.begin(), ids.end(), "vacuum_seal"), ids.end());
    ids = Gear_EligibleIds("armour_chest", steel, 3);
    EXPECT_NE(std::find(ids.begin(), ids.end(), "vacuum_seal"), ids.end());
}

TEST(Gear, RangedKindUsesTheRangedRows) { // (#3386)
    ASSERT_TRUE(Composed_Load());
    const std::string d = ItemData::Set(ItemData::Set("", "r", "2"), "a", "add_cold:1500,dmg_pct:100");
    const GearMods m = Gear_ModsOf("ranged", d);
    EXPECT_NEAR(m.get("add_cold"), 1.5f, 1e-4f);
    EXPECT_FLOAT_EQ(m.get("dmg_pct"), 0.0f) << "dmg_pct is a weapon-kind row, not ranged";
    const std::vector<std::string> want = { "add_heat", "add_cold", "add_energy", "crit_chance", "crit_dmg" };
    EXPECT_EQ(Gear_EligibleIds("ranged", "", 2), want);
}

TEST(Gear, ModsClampAndSum) {
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string chest = Composed_MakeData("bronze", "fibre", "bronze");
    // dmg_pct:9000 clamped to max(0.10,0.40)*1000*1.1 = 440
    {
        std::string d = ItemData::Set(sword, "a", "dmg_pct:9000,durability:150");
        GearMods m = Gear_ModsOf("weapon_sword", d);
        EXPECT_NEAR(m.get("dmg_pct"), 0.44f, 1e-4f);
        EXPECT_NEAR(m.get("durability"), 0.15f, 1e-4f);
    }
    // crit_dmg is live since #3356: read like any affix
    {
        std::string d = ItemData::Set(sword, "a", "crit_dmg:100");
        GearMods m = Gear_ModsOf("weapon_sword", d);
        EXPECT_GT(m.get("crit_dmg"), 0.05f);
    }
    // empty data -> empty mods
    {
        GearMods m = Gear_ModsOf("weapon_sword", sword);
        EXPECT_EQ(m.get("dmg_pct"), 0.0f);
    }
    // res_slash does not fit weapon_sword
    {
        std::string d = ItemData::Set(sword, "a", "res_slash:50");
        GearMods m = Gear_ModsOf("weapon_sword", d);
        EXPECT_EQ(m.get("res_slash"), 0.0f);
    }
    // dmg_pct does not fit armour_chest
    {
        std::string d = ItemData::Set(chest, "a", "dmg_pct:100");
        GearMods m = Gear_ModsOf("armour_chest", d);
        EXPECT_EQ(m.get("dmg_pct"), 0.0f);
    }
    // flat_armour:1000 on chest: share 0.40 -> 0.4
    {
        std::string d = ItemData::Set(chest, "a", "flat_armour:1000");
        GearMods m = Gear_ModsOf("armour_chest", d);
        EXPECT_NEAR(m.get("flat_armour"), 0.4f, 1e-4f);
    }
    // res_slash:60 and res_all:30 on chest (slot-scaled)
    {
        std::string d = ItemData::Set(chest, "a", "res_slash:60,res_all:30");
        GearMods m = Gear_ModsOf("armour_chest", d);
        EXPECT_NEAR(m.get("res_slash"), 0.024f, 1e-4f);
        EXPECT_NEAR(m.get("res_all"), 0.012f, 1e-4f);
    }
    // lighter:100 on chest (not slot-scaled)
    {
        std::string d = ItemData::Set(chest, "a", "lighter:100");
        GearMods m = Gear_ModsOf("armour_chest", d);
        EXPECT_NEAR(m.get("lighter"), 0.1f, 1e-4f);
    }
    // armour_legs flat_armour:1000: share 0.30 -> 0.3
    {
        std::string d = ItemData::Set(chest, "a", "flat_armour:1000");
        GearMods m = Gear_ModsOf("armour_legs", d);
        EXPECT_NEAR(m.get("flat_armour"), 0.3f, 1e-4f);
    }
    // repeated id counts once (Gear_AffixesOf deduplicates)
    {
        std::string d = ItemData::Set(sword, "a", "dmg_pct:111,dmg_pct:50");
        GearMods m = Gear_ModsOf("weapon_sword", d);
        EXPECT_NEAR(m.get("dmg_pct"), 0.111f, 1e-4f);
    }
}

TEST(Gear, TextFormats) {
    ASSERT_TRUE(Composed_Load());
    const GearRow* r1 = Gear_Row("dmg_pct");
    ASSERT_NE(r1, nullptr);
    EXPECT_EQ(Gear_FormatValue(*r1, 111), "+11.1% damage");
    const GearRow* r2 = Gear_Row("durability");
    ASSERT_NE(r2, nullptr);
    EXPECT_EQ(Gear_FormatValue(*r2, 183), "+18.3% durability");
    const GearRow* r3 = Gear_Row("res_slash");
    ASSERT_NE(r3, nullptr);
    EXPECT_EQ(Gear_FormatValue(*r3, 65), "+6.5% slash resistance");
    const GearRow* r4 = Gear_Row("flat_armour");
    ASSERT_NE(r4, nullptr);
    EXPECT_EQ(Gear_FormatValue(*r4, 2143), "+2.1 armour");
    const GearRow* r5 = Gear_Row("stamina_cost");
    ASSERT_NE(r5, nullptr);
    EXPECT_EQ(Gear_FormatValue(*r5, 150), "-15% stamina per attack");
    EXPECT_EQ(Gear_FormatValue(*r1, 100), "+10% damage");
}

TEST(Gear, HeaderAndAffixLines) {
    ASSERT_TRUE(Composed_Load());
    // Header with rarity > 0
    {
        std::string d = ItemData::Set(Composed_MakeData("bronze"), "r", "2");
        GearLine line = Gear_HeaderLine("Bronze sword", d);
        EXPECT_EQ(line.text, "Bronze sword  (Rare)");
        EXPECT_EQ(line.rgb, 0x508CF0u);
    }
    // Header with Common rarity
    {
        std::string d = Composed_MakeData("bronze");
        GearLine line = Gear_HeaderLine("Bronze sword", d);
        EXPECT_EQ(line.text, "");
    }
    // AffixLines active
    {
        std::string d = ItemData::Set(Composed_MakeData("bronze"), "r", "2");
        d = ItemData::Set(d, "a", "dmg_pct:111,durability:183");
        std::vector<GearLine> lines = Gear_AffixLines("weapon_sword", d, true);
        ASSERT_EQ(lines.size(), 2u);
        EXPECT_EQ(lines[0].text, "+11.1% damage");
        EXPECT_EQ(lines[0].rgb, 0x508CF0u);
        EXPECT_EQ(lines[1].text, "+18.3% durability");
        EXPECT_EQ(lines[1].rgb, 0x508CF0u);
    }
    // AffixLines inactive
    {
        std::string d = ItemData::Set(Composed_MakeData("bronze"), "r", "2");
        d = ItemData::Set(d, "a", "dmg_pct:111,durability:183");
        std::vector<GearLine> lines = Gear_AffixLines("weapon_sword", d, false);
        ASSERT_EQ(lines.size(), 2u);
        EXPECT_EQ(lines[0].text, "+11.1% damage (inactive: worn out)");
        EXPECT_EQ(lines[0].rgb, 0x787878u);
        EXPECT_EQ(lines[1].text, "+18.3% durability (inactive: worn out)");
        EXPECT_EQ(lines[1].rgb, 0x787878u);
    }
    // armour_chest share-scaled display
    {
        std::string d = ItemData::Set(Composed_MakeData("bronze", "fibre", "bronze"), "r", "2");
        d = ItemData::Set(d, "a", "flat_armour:1200,res_slash:60");
        std::vector<GearLine> lines = Gear_AffixLines("armour_chest", d, true);
        ASSERT_EQ(lines.size(), 2u);
        EXPECT_EQ(lines[0].text, "+0.5 armour");
        EXPECT_EQ(lines[1].text, "+2.4% slash resistance");
    }
}

// ---- Roll tests ----

namespace {
// A test-only RNG that returns a fixed sequence of values, then 0.0.
struct ScriptedRng : GearRng {
    std::vector<double> values;
    size_t idx = 0;
    explicit ScriptedRng(std::vector<double> v) : values(std::move(v)) {}
    double next() override {
        if (idx < values.size()) return values[idx++];
        return 0.0;
    }
};
} // namespace

TEST(Gear, ScriptedRollSword) {
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    // rarity 2, draws: 0.0 (pick), 0.6 (value), 0.99 (pick), 0.0 (value)
    ScriptedRng rng({0.0, 0.6, 0.99, 0.0});
    const std::string result = Gear_Roll("weapon_sword", sword, 2, rng);
    EXPECT_EQ(Gear_RarityOf(result), 2);
    const std::vector<GearAffix> affixes = Gear_AffixesOf(result);
    ASSERT_EQ(affixes.size(), 2u);
    EXPECT_EQ(affixes[0].id, "dmg_pct");
    EXPECT_EQ(affixes[0].milli, 111);
    EXPECT_EQ(affixes[1].id, "durability");
    EXPECT_EQ(affixes[1].milli, 183);
    EXPECT_EQ(ItemData::Get(result, "a"), "dmg_pct:111,durability:183") << "one comma between entries";
    // h,g,b equal the input's
    EXPECT_EQ(ItemData::Get(result, "h"), ItemData::Get(sword, "h"));
    EXPECT_EQ(ItemData::Get(result, "g"), ItemData::Get(sword, "g"));
    EXPECT_EQ(ItemData::Get(result, "b"), ItemData::Get(sword, "b"));
}

TEST(Gear, ScriptedRollArmourMythic) {
    ASSERT_TRUE(Composed_Load());
    const std::string chest = Composed_MakeData("bronze", "fibre", "bronze");
    // rarity 4, every draw 0.0: picks first eligible each time (group exclusion removes same-group)
    ScriptedRng rng({0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
    const std::string result = Gear_Roll("armour_chest", chest, 4, rng);
    const std::vector<GearAffix> affixes = Gear_AffixesOf(result);
    ASSERT_EQ(affixes.size(), 4u);
    EXPECT_EQ(affixes[0].id, "flat_armour");
    EXPECT_EQ(affixes[0].milli, 2143);
    EXPECT_EQ(affixes[1].id, "res_blunt");
    EXPECT_EQ(affixes[1].milli, 65);
    EXPECT_EQ(affixes[2].id, "res_slash");
    EXPECT_EQ(affixes[2].milli, 65);
    EXPECT_EQ(affixes[3].id, "res_pierce");
    EXPECT_EQ(affixes[3].milli, 65);
}

TEST(Gear, GroupsAreExclusive) {
    ASSERT_TRUE(Composed_Load());
    GearTablesGuard g;
    ASSERT_TRUE(Gear_LoadText(
        "a | weapon | g | 0 | 10 | 1 | 1 | 1-2 | 1-2 | a\n"
        "b | weapon | g | 0 | 10 | 1 | 1 | 1-2 | 1-2 | b\n"
        "c | weapon | - | 0 | 10 | 1 | 1 | 1-2 | 1-2 | c\n", ""));
    const std::string sword = Composed_MakeData("bronze");
    // seeds 1..50, rarity 4: exactly 2 affixes, never both a and b
    for (uint64_t seed = 1; seed <= 50; ++seed) {
        const std::string result = Gear_RollForTest("weapon_sword", sword, 4, seed);
        const std::vector<GearAffix> affixes = Gear_AffixesOf(result);
        EXPECT_EQ(affixes.size(), 2u) << "seed " << seed;
        bool hasA = false, hasB = false;
        for (const GearAffix& a : affixes) {
            if (a.id == "a") hasA = true;
            if (a.id == "b") hasB = true;
        }
        EXPECT_FALSE(hasA && hasB) << "seed " << seed << " has both a and b";
    }
    // With only row a: rarity 4 gives exactly 1 affix
    ASSERT_TRUE(Gear_LoadText(
        "a | weapon | g | 0 | 10 | 1 | 1 | 1-2 | 1-2 | a\n", ""));
    for (uint64_t seed = 1; seed <= 50; ++seed) {
        const std::string result = Gear_RollForTest("weapon_sword", sword, 4, seed);
        const std::vector<GearAffix> affixes = Gear_AffixesOf(result);
        EXPECT_EQ(affixes.size(), 1u) << "seed " << seed;
    }
}

TEST(Gear, FloorsAndCapsHold) {
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const int expectedCounts[] = { 1, 2, 3, 4, 4 }; // rarity 1..5
    for (int rarity = 1; rarity <= 5; ++rarity) {
        for (uint64_t seed = 1; seed <= 200; ++seed) {
            const std::string result = Gear_RollForTest("weapon_sword", sword, rarity, seed);
            const std::vector<GearAffix> affixes = Gear_AffixesOf(result);
            EXPECT_EQ((int)affixes.size(), expectedCounts[rarity - 1]) << "rarity " << rarity << " seed " << seed;
            // no id twice
            std::vector<std::string> ids;
            for (const GearAffix& a : affixes) ids.push_back(a.id);
            for (size_t i = 0; i < ids.size(); ++i)
                for (size_t j = i + 1; j < ids.size(); ++j)
                    EXPECT_NE(ids[i], ids[j]) << "duplicate id in rarity " << rarity << " seed " << seed;
            // each value in range
            const int tier = Gear_TierOf("weapon_sword", sword);
            for (const GearAffix& a : affixes) {
                const GearRow* row = Gear_Row(a.id);
                ASSERT_NE(row, nullptr);
                float lo = 0, hi = 0;
                Gear_Range(*row, tier, lo, hi);
                const double v = (double)a.milli / 1000.0;
                const double minV = (double)lo + (double)GearTune::kFloor[rarity] * (double)(hi - lo) - 0.0006;
                const double maxV = (double)lo + (double)GearTune::kCap[rarity] * (double)(hi - lo) + 0.0006;
                EXPECT_GE(v, minV) << a.id << " rarity " << rarity << " seed " << seed;
                EXPECT_LE(v, maxV) << a.id << " rarity " << rarity << " seed " << seed;
            }
        }
    }
    // rarity 0 returns the data unchanged
    EXPECT_EQ(Gear_RollForTest("weapon_sword", sword, 0, 42), sword);
}

TEST(Gear, SeededRollIsDeterministic) {
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    // same args twice give the same string
    const std::string r1 = Gear_RollForTest("weapon_sword", sword, 3, 7);
    const std::string r2 = Gear_RollForTest("weapon_sword", sword, 3, 7);
    EXPECT_EQ(r1, r2);
    // seeds 1..10 of rarity-4 chest give at least 2 different strings
    const std::string chest = Composed_MakeData("bronze", "fibre", "bronze");
    std::set<std::string> results;
    for (uint64_t seed = 1; seed <= 10; ++seed)
        results.insert(Gear_RollForTest("armour_chest", chest, 4, seed));
    EXPECT_GE(results.size(), 2u);
    // ItemData::Valid(result)
    EXPECT_TRUE(ItemData::Valid(r1));
    // the worst-case record (a steel chest with the longest keys) of rarity 4 and 5, seeds 1..200: Valid and size() <= 200
    std::string steelChest = Composed_MakeData("steel", "fibre", "steel", 130);
    steelChest = ItemData::SetInt(steelChest, "w", 99999);
    steelChest = ItemData::Set(steelChest, "j", "ruby,sapphire");
    for (int rarity = 4; rarity <= 5; ++rarity) {
        for (uint64_t seed = 1; seed <= 200; ++seed) {
            const std::string result = Gear_RollForTest("armour_chest", steelChest, rarity, seed);
            EXPECT_TRUE(ItemData::Valid(result)) << "rarity " << rarity << " seed " << seed;
            EXPECT_LE(result.size(), 200u) << "rarity " << rarity << " seed " << seed;
        }
    }
}

TEST(Gear, UniquesTextParses) {
    ASSERT_TRUE(Gear_LoadUniquesText(
        "u1 | weapon | dmg_pct:400,atk_speed:150 | - | A sword\n"
        "u2 | armour,chest | flat_armour:8000 | warden | A plate\n",
        "warden | 4 | res_heat:150,res_cold:150 | flat_armour:4000 | res_all:80\n"
        "storm | 2 | atk_speed:100 | - | -\n"));
    ASSERT_EQ(Gear_Uniques().size(), 2u);
    const GearUnique* u1 = Gear_Unique("u1");
    ASSERT_NE(u1, nullptr);
    ASSERT_EQ(u1->kinds.size(), 1u);
    EXPECT_EQ(u1->kinds[0], "weapon");
    ASSERT_EQ(u1->mods.size(), 2u);
    EXPECT_EQ(u1->mods[0].id, "dmg_pct");
    EXPECT_EQ(u1->mods[0].milli, 400);
    EXPECT_EQ(u1->mods[1].id, "atk_speed");
    EXPECT_EQ(u1->mods[1].milli, 150);
    EXPECT_EQ(u1->setId, "-");
    EXPECT_EQ(u1->text, "A sword");
    const GearUnique* u2 = Gear_Unique("u2");
    ASSERT_NE(u2, nullptr);
    EXPECT_EQ(u2->setId, "warden");
    ASSERT_EQ(u2->kinds.size(), 2u);
    EXPECT_EQ(u2->kinds[0], "armour");
    EXPECT_EQ(u2->kinds[1], "chest");
    EXPECT_EQ(Gear_Unique("nope"), nullptr);
    ASSERT_EQ(Gear_Sets().size(), 2u);
    const GearSetDef* warden = Gear_Set("warden");
    ASSERT_NE(warden, nullptr);
    EXPECT_EQ(warden->pieces, 4);
    EXPECT_EQ(warden->bonus[0].size(), 2u);
    EXPECT_EQ(warden->bonus[1].size(), 1u);
    EXPECT_EQ(warden->bonus[2].size(), 1u);
    EXPECT_EQ(warden->bonus[0][0].id, "res_heat");
    EXPECT_EQ(warden->bonus[0][0].milli, 150);
    EXPECT_EQ(warden->bonus[0][1].id, "res_cold");
    EXPECT_EQ(warden->bonus[0][1].milli, 150);
    const GearSetDef* storm = Gear_Set("storm");
    ASSERT_NE(storm, nullptr);
    EXPECT_EQ(storm->pieces, 2);
    EXPECT_EQ(storm->bonus[0].size(), 1u);
    EXPECT_EQ(storm->bonus[1].size(), 0u);
    EXPECT_EQ(storm->bonus[2].size(), 0u);
    EXPECT_EQ(Gear_Set("x"), nullptr);
}

TEST(Gear, UniquesTextRejects) {
    // load the good texts first
    ASSERT_TRUE(Gear_LoadUniquesText(
        "u1 | weapon | dmg_pct:400,atk_speed:150 | - | A sword\n"
        "u2 | armour,chest | flat_armour:8000 | warden | A plate\n",
        "warden | 4 | res_heat:150,res_cold:150 | flat_armour:4000 | res_all:80\n"
        "storm | 2 | atk_speed:100 | - | -\n"));
    // uniques: 4 columns
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | dmg_pct:400 | -\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: 6 columns
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | dmg_pct:400 | - | text | extra\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: id "U1" (uppercase)
    EXPECT_FALSE(Gear_LoadUniquesText("U1 | weapon | dmg_pct:400 | - | A sword\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: repeated id "u1"
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | dmg_pct:400 | - | A sword\nu1 | armour | flat_armour:100 | - | B\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: kind "widget"
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | widget | dmg_pct:400 | - | A sword\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: mods "-"
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | - | - | A sword\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: mods "dmg_pct:x"
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | dmg_pct:x | - | A sword\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: mods "dmg_pct:1,dmg_pct:2" (repeated id)
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | dmg_pct:1,dmg_pct:2 | - | A sword\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: set "Warden" (uppercase)
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | dmg_pct:400 | Warden | A sword\n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // uniques: empty text
    EXPECT_FALSE(Gear_LoadUniquesText("u1 | weapon | dmg_pct:400 | - | \n", ""));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // sets: pieces "1"
    EXPECT_FALSE(Gear_LoadUniquesText("", "warden | 1 | atk_speed:100 | - | -\n"));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // sets: pieces "5"
    EXPECT_FALSE(Gear_LoadUniquesText("", "warden | 5 | atk_speed:100 | - | -\n"));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // sets: pieces "x"
    EXPECT_FALSE(Gear_LoadUniquesText("", "warden | x | atk_speed:100 | - | -\n"));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // sets: pieces 2 with b3 "atk_speed:100" (should be "-")
    EXPECT_FALSE(Gear_LoadUniquesText("", "warden | 2 | atk_speed:100 | atk_speed:100 | -\n"));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // sets: pieces 4 with b3 "-" (should have mods)
    EXPECT_FALSE(Gear_LoadUniquesText("", "warden | 4 | atk_speed:100 | - | atk_speed:100\n"));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // sets: repeated set id
    EXPECT_FALSE(Gear_LoadUniquesText("", "warden | 2 | atk_speed:100 | - | -\nwarden | 3 | atk_speed:100 | flat_armour:100 | -\n"));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
    // missing files
    EXPECT_FALSE(Gear_LoadUniques("no_such_uniques.txt", "no_such_sets.txt"));
    EXPECT_EQ(Gear_Uniques().size(), 2u);
    EXPECT_EQ(Gear_Sets().size(), 2u);
}

TEST(Gear, UniquesDefaultFilesLoad) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(Gear_LoadUniques());

    EXPECT_EQ(Gear_Uniques().size(), 7u);
    EXPECT_EQ(Gear_Sets().size(), 3u);

    // Every unique: mods non-empty; caps, set, and kinds coverage
    for (const GearUnique& u : Gear_Uniques()) {
        EXPECT_FALSE(u.mods.empty());
        for (const GearAffix& m : u.mods) {
            const GearRow* r = Gear_Row(m.id);
            ASSERT_TRUE(r != nullptr);
            EXPECT_TRUE(r->live);
            EXPECT_TRUE(m.milli <= (int)(std::max(r->hi0, r->hi7) * 1000.0 * GearTune::kMaxOver));
        }
        if (u.setId != "-") {
            EXPECT_TRUE(Gear_Set(u.setId) != nullptr);
        }
        // Every kind k of u appears in the kinds of at least one of u's mods' affix rows
        for (const std::string& k : u.kinds) {
            bool found = false;
            for (const GearAffix& m : u.mods) {
                const GearRow* r = Gear_Row(m.id);
                if (r) {
                    for (const std::string& rk : r->kinds) {
                        if (rk == k) { found = true; break; }
                    }
                }
                if (found) break;
            }
            EXPECT_TRUE(found);
        }
    }

    // Every set: pieces 2..4; bonus checks
    for (const GearSetDef& s : Gear_Sets()) {
        EXPECT_TRUE(s.pieces >= 2 && s.pieces <= 4);
        for (int t = 2; t <= 4; ++t) {
            bool nonEmpty = !s.bonus[t - 2].empty();
            if (t <= s.pieces) {
                EXPECT_TRUE(nonEmpty);
                for (const GearAffix& m : s.bonus[t - 2]) {
                    const GearRow* r = Gear_Row(m.id);
                    ASSERT_TRUE(r != nullptr);
                    EXPECT_TRUE(r->live);
                    EXPECT_TRUE(m.milli <= (int)(std::max(r->hi0, r->hi7) * 1000.0 * GearTune::kMaxOver));
                }
            } else {
                EXPECT_FALSE(nonEmpty);
            }
        }
    }

    // Gear_ModsOf reuse: a unique is an ordinary gear row with fixed mods
    {
        const GearUnique* u = Gear_Unique("emberbrand");
        ASSERT_TRUE(u != nullptr);
        std::string list;
        for (size_t i = 0; i < u->mods.size(); ++i) {
            if (i > 0) list += ",";
            list += u->mods[i].id + ":" + std::to_string(u->mods[i].milli);
        }
        // list should be "dmg_pct:400,atk_speed:150,add_heat:16000"
        EXPECT_EQ(list, "dmg_pct:400,atk_speed:150,add_heat:16000");
        const GearMods m = Gear_ModsOf("weapon_sword", "r=5;a=" + list);
        EXPECT_NEAR(m.get("dmg_pct"), 0.40f, 1e-5f);
        EXPECT_NEAR(m.get("atk_speed"), 0.15f, 1e-5f);
        EXPECT_NEAR(m.get("add_heat"), 16.0f, 1e-5f);
    }
}

TEST(Gear, UniqueTooltipLines) {
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Gear_Load());
    ASSERT_TRUE(Gear_LoadUniques());
    std::string d = ItemData::Set(Composed_MakeData("bronze"), "u", "emberbrand");
    d = ItemData::SetInt(d, "r", 3);
    GearLine line = Gear_HeaderLine("Bronze sword", d);
    EXPECT_EQ(line.text, "Bronze sword  (emberbrand)");
    EXPECT_EQ(line.rgb, 0xAA5ADCu); // Epic: the record keeps its rarity
    std::vector<GearLine> lines = Gear_AffixLines("weapon_sword", d, true);
    ASSERT_EQ(lines.size(), 3u); // emberbrand's three fixed mods, uniques.txt file order
    EXPECT_EQ(lines[0].text, "+40% damage");
    EXPECT_EQ(lines[1].text, "+15% attack speed");
    EXPECT_EQ(lines[2].text, "+16 heat damage");
    EXPECT_EQ(lines[0].rgb, 0xAA5ADCu);
}

TEST(Gear, UniqueRecordKeyRoundTrip) {
    ASSERT_TRUE(Gear_LoadUniques());
    std::string d = ItemData::Set(Composed_MakeData("bronze"), "u", "emberbrand");
    d = ItemData::SetInt(d, "r", 3);
    EXPECT_TRUE(ItemData::Valid(d));
    EXPECT_EQ(ItemData::Get(d, "u"), "emberbrand");
    const GearUnique* u = Gear_UniqueOf(d);
    ASSERT_NE(u, nullptr);
    EXPECT_EQ(Gear_RarityOf(d), 3);
    EXPECT_TRUE(Gear_AffixesOf(d).empty());
    EXPECT_EQ(Gear_UniqueOf(Composed_MakeData("bronze")), nullptr);
    EXPECT_EQ(Gear_UniqueOf(ItemData::Set(Composed_MakeData("bronze"), "u", "nope")), nullptr);
}

TEST(Gear, UniqueModsReachGearModsOf) {
    ASSERT_TRUE(Gear_LoadUniques());
    std::string d = ItemData::Set(Composed_MakeData("bronze"), "u", "emberbrand");
    d = ItemData::SetInt(d, "r", 3);
    const GearMods m = Gear_ModsOf("weapon", d);
    EXPECT_NEAR(m.get("dmg_pct"), 0.4f, 1e-4f);
    EXPECT_NEAR(m.get("atk_speed"), 0.15f, 1e-4f);
    EXPECT_NEAR(m.get("add_heat"), 16.0f, 1e-3f);
    EXPECT_FLOAT_EQ(Gear_ModsOf("weapon", Composed_MakeData("bronze")).get("dmg_pct"), 0.0f);
}
#endif
