#include "elites.h"

#include "gear.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <utility>

// (#3355) The elite table (resources/data/elites.txt): which mods exist, what they are called, their colour and their
// numbers, and how often each spawn kind rolls one. Loaded once from the data file; a test loads its own text.
namespace {
struct ChanceRow { float pct = 0, hard = 0; }; // one elite_chance line: the kind's percent and its hard multiple
struct State {
    std::vector<EliteMod> mods; // file order: a row's id is its index + 1
    std::map<std::string, ChanceRow> rows; // source name -> its chance row (a source with no row spawns no elite)
    std::vector<std::pair<std::string, float>> drops; // the elite_drop lines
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
// A whole number: strtof leaves `*end == '\0'`, so "1.25x" is no number.
bool ToFloat(const std::string& v, float& out) {
    char* end = nullptr;
    const float f = strtof(v.c_str(), &end);
    if (!end || end == v.c_str() || *end != '\0') return false;
    out = f;
    return true;
}
void EnsureLoaded() { if (!st.loaded) Elites_Load(); }
} // namespace

float EliteMod::Num(const char* k, float def) const {
    const auto it = nums.find(k);
    return it == nums.end() ? def : it->second;
}

bool Elites_LoadText(const std::string& text, std::string& error) {
    State p; // parse into a fresh state: an error leaves the previous one alone
    error.clear();
    std::istringstream in(text);
    std::string line;
    int lineNo = 0;
    auto bad = [&](const std::string& why) { error = "elites.txt:" + std::to_string(lineNo) + ": " + why; return false; };
    while (std::getline(in, line)) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::vector<std::string> f = Fields(line);
        if (f.empty() || f[0].empty()) return bad("empty line");
        std::string word, arg; // the first field is `<word> <arg>`
        { std::istringstream head(f[0]); head >> word >> arg; }
        if (word.empty()) return bad("empty line");
        if (word == "elite") {
            // elite <key> | <Name> | r g b | <key> <value> | ...
            if (arg.empty()) return bad("elite <key> | <Name> | r g b | <key> <value> | ...");
            EliteMod m;
            m.id = (int)p.mods.size() + 1;
            m.key = arg;
            if (f.size() < 3) return bad("elite '" + m.key + "' needs a name and a colour");
            m.name = f[1];
            if (m.name.empty()) return bad("elite '" + m.key + "' needs a name and a colour");
            { // the colour: three integers 0-255, nothing else in the field
                std::istringstream col(f[2]);
                long v[3] = {};
                if (!(col >> v[0] >> v[1] >> v[2]) || v[0] < 0 || v[0] > 255 || v[1] < 0 || v[1] > 255 || v[2] < 0 || v[2] > 255)
                    return bad("elite '" + m.key + "' colour is 3 integers 0-255");
                std::string extra;
                if (col >> extra) return bad("elite '" + m.key + "' colour is 3 integers 0-255");
                m.r = (unsigned char)v[0]; m.g = (unsigned char)v[1]; m.b = (unsigned char)v[2];
            }
            for (size_t i = 3; i < f.size(); ++i) { // the mod's numbers: `<key> <value>` pairs
                std::istringstream field(f[i]);
                std::string k;
                float v = 0;
                if (!(field >> k) || k.empty()) return bad("unknown field '" + f[i] + "'");
                if (!(field >> v)) return bad("elite '" + m.key + "' field '" + k + "' is a number");
                std::string extra;
                if (field >> extra) return bad("elite '" + m.key + "' field '" + k + "' is a number");
                if (m.nums.count(k)) return bad("elite '" + m.key + "' writes " + k + " twice");
                m.nums[k] = v;
            }
            for (const EliteMod& o : p.mods) if (o.key == m.key) return bad("elite '" + m.key + "' is used twice");
            p.mods.push_back(m);
        } else if (word == "elite_chance") {
            // elite_chance <source> | pct <0-100> | hard <>=1>
            if (arg.empty()) return bad("elite_chance <source> | pct <0-100> | hard <>=1>");
            const std::string source = arg;
            bool known = false; // one of the five kinds the game spawns in
            for (const char* n : { "surface", "cave", "poi_t1", "poi_t3", "trial" }) if (source == n) known = true;
            if (!known) return bad("unknown source '" + source + "'");
            float percent = 0, multiplier = 0;
            for (size_t i = 1; i < f.size(); ++i) {
                std::istringstream field(f[i]);
                std::string k;
                float v = 0;
                if (!(field >> k) || k.empty()) return bad("unknown field '" + f[i] + "'");
                if (!(field >> v)) return bad(k + " is a number");
                std::string extra;
                if (field >> extra) return bad(k + " is a number");
                if (k == "pct") {
                    if (v < 0 || v > 100) return bad("pct is a percent 0-100");
                    percent = v;
                } else if (k == "hard") {
                    if (v < 1) return bad("hard is >= 1");
                    multiplier = v;
                } else return bad("unknown field '" + k + "'");
            }
            if (p.rows.count(source)) return bad("elite_chance '" + source + "' is used twice");
            p.rows[source] = ChanceRow{ percent, multiplier };
        } else if (word == "elite_drop") {
            // elite_drop <item> | pct <0-100>
            std::istringstream field(f.size() == 2 ? f[1] : std::string());
            std::string k, extra;
            float v = -1;
            if (arg.empty() || !(field >> k >> v) || k != "pct" || v < 0 || v > 100 || (field >> extra)) return bad("elite_drop <item> | pct <0-100>");
            p.drops.push_back({ arg, v });
        } else return bad("unknown line '" + word + "'");
    }
    st = std::move(p); // every line was good: swap the table in
    st.loaded = true;
    return true;
}

bool Elites_Load(const char* path) {
    std::ifstream f(path, std::ios::binary);
    std::string error;
    if (!f) { printf("elites: can't read %s\n", path); st.loaded = true; return false; } // (an empty table: nothing rolls an elite)
    std::stringstream ss; ss << f.rdbuf();
    if (!Elites_LoadText(ss.str(), error)) { printf("%s\n", error.c_str()); st.loaded = true; return false; }
    return true;
}

const std::vector<std::pair<std::string, float>>& Elites_Drops() {
    EnsureLoaded();
    return st.drops;
}
int Elites_Count() {
    EnsureLoaded();
    return (int)st.mods.size();
}
const EliteMod* Elites_Mod(int id) {
    EnsureLoaded();
    if (id < 1 || id > (int)st.mods.size()) return nullptr;
    return &st.mods[(size_t)id - 1];
}
const char* Elites_Label(int id) {
    const EliteMod* m = Elites_Mod(id);
    return m ? m->name.c_str() : "";
}
float Elites_ChancePct(const EliteSite& s) {
    static const char* names[] = { "surface", "cave", "poi_t1", "poi_t3", "trial" }; // the source names of the rows
    const int k = (int)s.source;
    if (k < 0 || k > 4) return 0;
    EnsureLoaded();
    const std::string name = names[k];
    const auto row = st.rows.find(name);
    if (row == st.rows.end()) return 0; // no row for this kind: no elite spawns there
    float out = row->second.pct;
    if (s.hard) out *= row->second.hard;
    return std::min(out, 40.0f); // never more than 40 percent of a kind's spawns
}

// (#3355) Which mod this spawn rolls: 0 = plain, else an id in 1..Elites_Count().
// The seed is keyed by the world seed and the spawn's net id, not by any stream the creature draws from, so the same
// spawn rolls the same elite after a save/load or on another client of the same world - the creature's own rng is
// shared with its movement and attacks and would drift.
uint8_t Elite_Roll(uint64_t worldSeed, uint64_t netId, const EliteSite& s) {
    const std::string text = std::to_string(worldSeed) + "|elite|" + std::to_string(netId);
    uint64_t h = 14695981039346656037ull; // FNV-1a 64 over that key
    for (unsigned char c : text) { h ^= c; h *= 1099511628211ull; }
    GearSplitMix rng(h);
    const float pct = Elites_ChancePct(s);
    const int count = Elites_Count();
    if (count == 0 || pct <= 0) return 0; // nothing to roll: don't draw, the next spawn keeps the first value
    if (!(rng.next() < (double)pct / 100.0)) return 0; // a plain creature of this kind
    return (uint8_t)(1 + std::min(count - 1, (int)std::floor(rng.next() * (double)count))); // uniform over 1..Count
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
struct ElitesGuard { // the shipped file back after a test swaps the table through Elites_LoadText
    ~ElitesGuard() { std::string e; Elites_Load(); }
};
// The shipped 8 rows (the file, without its comment).
const char* kRows =
    "elite frenzied  | Frenzied  | 230 70 50 | speed 1.25 | cooldown 0.7 | windup 0.85\n"
    "elite armoured | Armoured | 150 160 175 | resist_all 0.30 | slow 0.90\n"
    "elite venomous | Venomous | 120 220 60 | poison_chance 1.0 | extra_poison_s 6\n"
    "elite vampiric | Vampiric | 170 30 90 | leech 0.50 | heal_cap 0.25\n"
    "elite shielded | Shielded | 80 170 255 | shield_hp 0.40 | regen_delay 6 | regen_rate 0.05\n"
    "elite splitting | Splitting | 220 200 60 | pieces 2 | piece_health 0.35 | piece_dmg 0.6\n"
    "elite volatile | Volatile | 255 140 20 | blast_radius 3.5 | blast_dmg 0.9 | fuse 1.2 | burn_s 4\n"
    "elite tracker | Tracker | 200 120 255 | sense_x 2.0 | forget_x 2.0 | hear_x 2.0 | no_dark_penalty 1\n";
}

// (#3355) The shipped file loads: 8 mods in its order, their names, their numbers and no chance anywhere.
TEST(Elites, LoadsTable) {
    ElitesGuard guard;
    std::string error;
    ASSERT_TRUE(Elites_Load()) << error;
    ASSERT_EQ(Elites_Count(), 8);
    for (int id = 1; id <= 8; ++id) {
        const EliteMod* m = Elites_Mod(id);
        ASSERT_NE(m, nullptr) << "id " << id;
        EXPECT_EQ(m->id, id);
        for (int other = id + 1; other <= 8; ++other) EXPECT_NE(m->key, Elites_Mod(other)->key) << "id " << id;
    }
    EXPECT_STREQ(Elites_Label(1), "Frenzied");
    EXPECT_STREQ(Elites_Label(8), "Tracker");
    EXPECT_STREQ(Elites_Label(0), "");
    EXPECT_STREQ(Elites_Label(9), "");
    EXPECT_EQ(Elites_Mod(0), nullptr);
    EXPECT_EQ(Elites_Mod(9), nullptr);
    EXPECT_FLOAT_EQ(Elites_Mod(1)->Num("speed"), 1.25f);
    EXPECT_FLOAT_EQ(Elites_Mod(1)->Num("windup"), 0.85f);
    EXPECT_EQ(Elites_Mod(8)->r, 200);
    EXPECT_EQ(Elites_Mod(8)->Num("missing", 3.0f), 3.0f);
    const float kPct[5] = { 2, 3, 6, 15, 25 };
    for (int k = 0; k <= 4; ++k) {
        EXPECT_FLOAT_EQ(Elites_ChancePct({ (EliteSource)k, false }), kPct[k]);
        EXPECT_FLOAT_EQ(Elites_ChancePct({ (EliteSource)k, true }), kPct[k] * 1.5f);
    }
}

// (#3355) The chance rule: the row's percent, x hard's on hard difficulty, at most 40.
TEST(Elites, ChanceRule) {
    ElitesGuard guard;
    std::string error;
    ASSERT_TRUE(Elites_LoadText(std::string(kRows) +
                                "elite_chance cave  | pct 3   | hard 1.5\n"
                                "elite_chance trial | pct 100 | hard 1.5\n", error)) << error;
    ASSERT_EQ(Elites_Count(), 8);
    EXPECT_FLOAT_EQ(Elites_ChancePct({ EliteSource::Cave, false }), 3.0f);
    EXPECT_FLOAT_EQ(Elites_ChancePct({ EliteSource::Cave, true }), 4.5f);
    EXPECT_FLOAT_EQ(Elites_ChancePct({ EliteSource::Trial, false }), 40.0f) << "capped at 40 percent";
    EXPECT_FLOAT_EQ(Elites_ChancePct({ EliteSource::Surface, false }), 0.0f) << "no row for it";
}

// (#3355) A bad line is refused with the line it is on, and the table stays as it was.
TEST(Elites, BadTextFails) {
    ElitesGuard guard;
    ASSERT_TRUE(Elites_Load()) << "the shipped file";
    const int before = Elites_Count();
    std::string error;
    EXPECT_FALSE(Elites_LoadText(std::string(kRows) + "elite bad | Bad | 300 0 0\n", error));
    EXPECT_NE(error.find(":9"), std::string::npos) << error;
    EXPECT_FALSE(Elites_LoadText(std::string(kRows) + "elite frenzied | Twice | 1 2 3\n", error));
    EXPECT_NE(error.find(":9"), std::string::npos) << error;
    EXPECT_FALSE(Elites_LoadText(std::string(kRows) + "elite_chance nowhere | pct 5\n", error));
    EXPECT_NE(error.find(":9"), std::string::npos) << error;
    EXPECT_FALSE(Elites_LoadText(std::string(kRows) + "elite_nope surface | pct 5\n", error));
    EXPECT_NE(error.find(":9"), std::string::npos) << error;
    EXPECT_FALSE(Elites_LoadText(std::string(kRows) + "elite short | NoColour\n", error));
    EXPECT_NE(error.find(":9"), std::string::npos) << error;
    EXPECT_EQ(Elites_Count(), before);
}

// (#3355) The spawn roll: keyed by the world seed and the spawn's net id, so it repeats and follows the chance rows.
TEST(Elites, SeededSpawnRate) {
    ElitesGuard guard;
    std::string error;
    ASSERT_TRUE(Elites_LoadText(std::string(kRows) +
                                "elite_chance cave | pct 3 | hard 1.5\n"
                                "elite_chance poi_t3 | pct 15 | hard 1.5\n", error)) << error;
    ASSERT_EQ(Elites_Count(), 8);
    // 20000 spawns of one kind: how many came out elite, and which id each one drew (0 = plain, so the draws line up).
    const int kN = 20000;
    auto rollAll = [&](uint64_t worldSeed, EliteSource src, bool hard, int* ids) {
        int elite = 0;
        for (int netId = 1; netId <= kN; ++netId) {
            ids[netId - 1] = Elite_Roll(worldSeed, (uint64_t)netId, { src, hard });
            if (ids[netId - 1] != 0) ++elite;
        }
        return 100.0 * (double)elite / (double)kN; // percent of the kind that spawned elite
    };
    std::vector<int> a(kN), b(kN), c(kN);
    EXPECT_NEAR(rollAll(42, EliteSource::Cave, false, a.data()), 3.0, 0.6);
    rollAll(42, EliteSource::Cave, false, b.data());
    for (int i = 0; i < kN; ++i) ASSERT_EQ(a[i], b[i]) << "spawn " << i + 1 << " drew a different elite on a second pass";
    rollAll(43, EliteSource::Cave, false, c.data());
    EXPECT_NE(a, c); // the key carries the world seed, so another world draws another list

    // Cave on hard difficulty: the row's hard multiple (x1.5) makes it 4.5 percent.
    EXPECT_NEAR(rollAll(42, EliteSource::Cave, true, a.data()), 4.5, 0.6);
    // Poi_t3 rolls at its own 15 percent.
    EXPECT_NEAR(rollAll(42, EliteSource::PoiT3, false, a.data()), 15.0, 1.5);
    // A kind with no row never rolls one.
    for (int netId = 1; netId <= kN; ++netId)
        ASSERT_EQ(Elite_Roll(42, (uint64_t)netId, { EliteSource::Surface, false }), 0) << "net id " << netId;

    // The 8 rows share the draws: a 40 percent kind spreads its elites over every id, none of them starved or hogging.
    std::string more; // a second table: the same file with one chance row
    ASSERT_TRUE(Elites_LoadText(std::string(kRows) + "elite_chance cave | pct 40 | hard 1\n", more)) << more;
    std::vector<int> counts(9, 0); // per id 1..8
    int elite = 0;
    for (int netId = 1; netId <= kN; ++netId) {
        const int id = Elite_Roll(42, (uint64_t)netId, { EliteSource::Cave, false });
        if (id == 0) continue;
        ++elite;
        ASSERT_GE(id, 1) << "net id " << netId;
        ASSERT_LE(id, 8) << "net id " << netId;
        ++counts[id];
    }
    ASSERT_GT(elite, 0);
    for (int id = 1; id <= 8; ++id) {
        const double share = 100.0 * (double)counts[id] / (double)elite;
        EXPECT_GE(share, 8.0) << "id " << id << " is " << share << " percent of the elites drawn";
        EXPECT_LE(share, 17.0) << "id " << id << " is " << share << " percent of the elites drawn";
    }
}
#endif
