#include "ritual.h"
#include "researchgate.h"
#include "spellsounds.h"

#include "tome.h"      // Aspects_Find: an "essence_<aspect>" reagent is that aspect's essence
#include "inventory.h" // itemDB.find: a plain reagent must be a real item

#include "burden.h"
#include "gameui.h"
#include "magic.h"
#include "net.h"       // Net_IsAuthority, gNetRole
#include "netclient.h" // (#5443) a joined client asks the server
#include "teamstore.h" // (#5443) TeamStore_LocalTeam
#include "playerinput.h"
#include "playerrecord.h"
#include "playersession.h"
#include "plots.h"
#include "survival.h"
#include "weather.h"
#include "world.h"

#include <imgui.h>
#include <algorithm>
#include <cmath>
#include <cstdio>   // sscanf (the strain field)
#include <cstdlib>
#ifdef _WIN32
#include <process.h>  // _putenv_s
#endif
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {
    std::vector<RitualDef> gRituals;      // filled by Ritual_LoadText
    std::map<std::string, int> gSets;     // the "set <name> <value>" lines; no v1 code reads them
    std::map<std::pair<int, std::string>, long long> gLastDay; // (team, id) -> last in-game day called; runtime only, never saved
    int Ritual_LocalTeam() { // (#5443) a joined client's team is the server's, its tome mirrored from it
        if (gNetRole == NetRole::Client && TeamStore_LocalTeam()) return TeamStore_LocalTeam();
        return Teams_Of(PlayerId_Local());
    }
    bool UnlockedFor(int team, const std::string& id) { return team > 0 && Tome_Unlocked(Tome_Team(team), "ritual:" + id); }
    constexpr float kRitualBurdenToll = 2.0f; // GUESS (#1259): burden a ritual itself adds
    constexpr int kRitualKey = KEY_SEMICOLON; // GUESS (#1259): unbound key; R is Act::Rotate
    bool gWindowOpen = false;
    std::string gSite;

    long long Ritual_DayNow() {
        const Planetoid* b = player.nearest;
        const float spin = b ? std::max({ fabsf(b->spin.x), fabsf(b->spin.y), fabsf(b->spin.z) }) : 0.0f;
        const double dayLength = spin > 1e-6f ? 360.0 / spin : 1200.0;
        return (long long)std::floor(WorldTime() / dayLength);
    }

    std::string Trim(const std::string& s) {
        const size_t a = s.find_first_not_of(" \t\r\n");
        if (a == std::string::npos) return {};
        return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
    }
    std::vector<std::string> Fields(const std::string& line) { // a ritual line: '|'-separated, every field trimmed
        std::vector<std::string> out;
        std::istringstream fs(line);
        for (std::string f; std::getline(fs, f, '|');) out.push_back(Trim(f));
        return out;
    }
    std::vector<std::string> Words(const std::string& s) {
        std::vector<std::string> out;
        std::istringstream in(s);
        for (std::string w; in >> w;) out.push_back(w);
        return out;
    }
    bool AllDigits(const std::string& s) {
        if (s.empty()) return false;
        for (char c : s) if (c < '0' || c > '9') return false;
        return true;
    }
    // Cut a set line's comment: everything from the first '#' to the end. The value token is read before the cut, so
    // "range 4  # note" keeps 4 and drops the note.
    std::string CutComment(const std::string& s) {
        const size_t h = s.find('#');
        return h == std::string::npos ? s : s.substr(0, h);
    }
    // A reagent is known when it is an aspect's essence or a real item.
    bool KnownItem(const std::string& item) {
        if (item.rfind("essence_", 0) == 0) return Aspects_Find(item.substr(8)) != nullptr;
        return itemDB.find(item) != nullptr;
    }
}

const std::vector<RitualDef>& Ritual_All() { return gRituals; }

const RitualDef* Ritual_Find(const std::string& id) {
    for (const RitualDef& r : gRituals) if (r.id == id) return &r;
    return nullptr;
}

bool Ritual_LoadText(const std::string& text, std::string& err) {
    std::vector<RitualDef> out;                 // built locally; the table is replaced only on success
    std::map<std::string, int> sets;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const std::string cut = Trim(line);
        if (cut.empty() || cut[0] == '#') continue; // blank and comment lines
        std::istringstream ls(cut);
        std::string kind; ls >> kind;
        if (kind == "set") {
            // Cut the comment first so a '#' inside the trailing text never hides a bad token.
            std::istringstream rs(Trim(CutComment(cut.substr(kind.size()))));
            std::string name, value;
            auto bad = [&](const std::string& what) { return "rituals.txt line " + std::to_string(lineNo) + ": set: " + what; };
            if (!(rs >> name >> value)) { err = bad("missing name or value"); return false; }
            if (name != "range" && name != "burden_add" && name != "weather_duration") {
                err = bad("unknown set name '" + name + "'"); return false;
            }
            if (!AllDigits(value)) { err = bad("value is not a number"); return false; }
            if (!sets.insert({ name, atoi(value.c_str()) }).second) {
                err = bad("duplicate set '" + name + "'"); return false;
            }
            continue;
        }
        if (kind != "ritual") {
            err = "rituals.txt line " + std::to_string(lineNo) + ": unknown line kind '" + kind + "'"; return false;
        }
        // A ritual line names its ritual in every problem, so the id is read before the rest.
        const auto f = Fields(cut);
        const auto head = Words(f.size() > 0 ? f[0] : std::string());
        const std::string id = head.size() > 1 ? head[1] : std::string();
        auto bad = [&](const std::string& what) { return "rituals.txt line " + std::to_string(lineNo) + ": ritual '" + id + "': " + what; };
        if (f.size() < 3 || id.empty() || Trim(f[1]).empty()) { err = bad("a ritual needs an id and a name"); return false; }
        RitualDef r;
        r.id = id;
        r.name = f[1];
        bool hasEffect = false, hasStrain = false, hasSites = false;
        for (size_t k = 2; k < f.size(); ++k) {
            std::istringstream fs(f[k]);
            std::string key; fs >> key;
            std::string rest; std::getline(fs, rest); rest = Trim(rest);
            if (key == "aspect" || key == "verb") { // glyph-resolution keys: kept as written
                if (key == "aspect") r.aspect = rest; else r.verb = rest;
            } else if (key == "effect") {
                hasEffect = true;
                std::istringstream es(rest);
                std::string what; es >> what;
                if (what == "cure_burden") {
                    std::string n; es >> n;
                    if (!AllDigits(n)) { err = bad("amount must be a number"); return false; }
                    r.effect = RitualEffect::CureBurden; r.amount = atoi(n.c_str()); r.duration = 0.0f;
                } else if (what == "weather") {
                    std::string weather; es >> weather;
                    static const char* kinds[] = { "clear", "cloudy", "rain", "storm", "snow", "fog" }; // WeatherKind order
                    int index = -1;
                    for (int i = 0; i < 6; ++i) if (weather == kinds[i]) { index = i; break; }
                    if (index < 0) { err = bad("unknown weather kind '" + weather + "'"); return false; }
                    std::string secs; es >> secs;
                    if (!AllDigits(secs)) { err = bad("seconds must be a number"); return false; }
                    r.effect = RitualEffect::Weather; r.amount = index; r.duration = (float)atoi(secs.c_str());
                } else {
                    err = bad("unknown effect kind '" + what + "' (cure_burden or weather)"); return false;
                }
            } else if (key == "reagents") {
                const auto w = Words(rest);
                if (w.size() % 2 != 0) { err = bad("reagents needs item count pairs"); return false; }
                for (size_t i = 0; i < w.size(); i += 2) {
                    const std::string& item = w[i];
                    const std::string& count = w[i + 1];
                    if (!AllDigits(count) || atoi(count.c_str()) < 1) { err = bad("reagent count must be at least 1"); return false; }
                    bool dup = false;
                    for (const auto& kv : r.reagents) if (kv.first == item) { dup = true; break; }
                    if (dup) { err = bad("duplicate reagent '" + item + "'"); return false; }
                    if (!KnownItem(item)) { err = bad("unknown reagent item '" + item + "'"); return false; }
                    r.reagents.push_back({ item, atoi(count.c_str()) });
                }
            } else if (key == "strain") {
                hasStrain = true;
                float v;
                if (sscanf(rest.c_str(), "%f", &v) != 1) { err = bad("strain is not a number"); return false; }
                r.strain = v;
            } else if (key == "sites") {
                hasSites = true;
                const auto w = Words(rest);
                if (w.empty()) { err = bad("sites needs at least one site"); return false; }
                for (const std::string& s : w) {
                    if (s != "circle" && s != "shrine") { err = bad("unknown site '" + s + "'"); return false; }
                    r.sites.push_back(s);
                }
            } else if (key == "daily") {
                if (!rest.empty()) { err = bad("unknown field '" + key + "'"); return false; }
                r.daily = true;
            } else {
                err = bad("unknown field '" + key + "'"); return false;
            }
        }
        if (!hasEffect) { err = bad("missing 'effect'"); return false; }
        if (!hasStrain) { err = bad("missing 'strain'"); return false; }
        if (!hasSites)  { err = bad("missing 'sites'"); return false; }
        out.push_back(r);
    }
    gRituals = std::move(out); // success: replace the table
    gSets = std::move(sets);
    return true;
}

RitualCheck Ritual_CheckStart(const RitualDef& r, const std::string& site, bool unlocked,
                              long long day, long long lastDay,
                              const std::map<std::string, int>& have, float precision) {
    // The [0.5, 1.5] clamp GUESS is the contract for the later glyph-precision step; v1 ignores precision.
    (void)precision;
    if (!unlocked) return { false, "not learned yet" };
    bool atSite = false;
    for (const std::string& s : r.sites) if (s == site) { atSite = true; break; }
    if (!atSite) return { false, "wrong site" };
    if (r.daily && lastDay == day) return { false, "already done today" };
    for (const auto& kv : r.reagents) {
        const std::string& item = kv.first;
        const int n = kv.second;
        if (have.count(item) == 0 || have.at(item) < n) return { false, "missing " + item };
    }
    return { true, "" };
}

float Ritual_Strain(const RitualDef& r, float precision) {
    // The [0.5, 1.5] clamp GUESS is the contract for the later glyph-precision step; v1 returns def.strain.
    (void)precision;
    return r.strain;
}

bool Ritual_Perform(const RitualCaster& by, const std::string& id, const std::string& site, float precision, std::string& why) {
    why = "";

    // 1. Magic gate
    if (!Magic_Enabled()) { why = "magic is off"; return false; }

    // 2. Ritual lookup
    const RitualDef* r = Ritual_Find(id);
    if (!r) { why = "unknown ritual"; return false; }

    // 3. Check start
    std::map<std::string, int> have;
    for (const auto& kv : r->reagents) have[kv.first] = by.inv.count(kv.first);
    auto it = gLastDay.find({ by.team, id });
    const long long lastDay = (it != gLastDay.end()) ? it->second : -1;
    const RitualCheck c = Ritual_CheckStart(*r, site, UnlockedFor(by.team, id), by.day, lastDay, have, precision);
    if (!c.ok) { why = c.why; return false; }

    // 4. Strain (backlash consumes nothing)
    if (Strain_Add(by.magic, Ritual_Strain(*r, precision))) {
        by.health = Burden_BacklashHealth(by.health, 100.0f);
        by.magic.pool = 0.0f;
        why = "backlash";
        return false;
    }

    // 5. Burden toll
    Burden_Add(by.magic, kRitualBurdenToll);

    // 6. Consume reagents
    for (const auto& kv : r->reagents) by.inv.remove(kv.first, kv.second);

    // 7. Effect
    if (r->effect == RitualEffect::CureBurden) {
        Burden_Cure(by.magic, (float)r->amount);
    } else {
        Weather_CallRitual(r->amount, r->duration);
    }

    // 8. Daily record
    gLastDay[{ by.team, id }] = by.day;
    return true;
}

bool Ritual_StartLocal(Scene& world, const std::string& id, const std::string& site, float precision, std::string& why) {
    (void)world;
    why = "";

    // Reagents, strain, burden and weather are the server's on a joined client: it asks (NetClient_Ritual) instead.
    if (Magic_Enabled() && !Net_IsAuthority()) { why = "rituals do not answer on a server yet"; return false; }

    const RitualCaster me{ LocalSession().magic, LocalSession().survival.health, inventory, Ritual_LocalTeam(), Ritual_DayNow() };
    if (!Ritual_Perform(me, id, site, precision, why)) {
        if (why == "not learned yet") GameUI_Toast("The circle does not know this rite yet");
        if (why == "backlash") GameUI_Toast("The ritual's strain breaks over you");
        // (#5254) Cued here and on a joined client's answer, not in Ritual_Perform: the host judges joined players' rituals.
        if (why != "magic is off" && why != "unknown ritual") SpellSounds_Cue("ritual_refuse", Sfx::Error, 0.5f);
        return false;
    }

    // 9. Quest count
    QuestBook_Count("arcane_ritual");
    ResearchGate_MarkRite(id);

    // 10. Sound and toast
    SpellSounds_Cue("ritual_start", Sfx::Craft, 0.7f); // (#5254)
    GameUI_Toast(TextFormat("%s complete", Ritual_Find(id)->name.c_str()));

    return true;
}

bool Ritual_Unlocked(const std::string& id) { return UnlockedFor(Ritual_LocalTeam(), id); }

bool Ritual_Load(const char* path) {
    std::ifstream f(path);
    if (!f) { printf("ritual: cannot read %s\n", path); return false; }
    std::stringstream ss; ss << f.rdbuf();
    std::string err;
    if (!Ritual_LoadText(ss.str(), err)) { printf("ritual: %s\n", err.c_str()); return false; }
    return true;
}

long long Ritual_GameDay() { return Ritual_DayNow(); }

std::string Ritual_NearSite(const PlotSet& plots, const DVec3& bodyLocal, DVec3* at) {
    std::string best;
    double bestSq = kRitualRange * kRitualRange; // squared metres: no sqrt per part
    for (const auto& plot : plots.plots) {
        if (!plot) continue;
        const Vector3 p = plot->toPlot(bodyLocal);
        for (const Part& part : plot->parts) {
            std::string site;
            if (part.type == PartType::TransmutationCircle) site = "circle";
            else if (part.type == PartType::Shrine) site = "shrine";
            else continue;
            // GUESS: the origin corner stands for the part; plot metres.
            const Vector3 spot = { part.origin.x * kCellSize, part.origin.y * kCellSize, part.origin.z * kCellSize };
            const Vector3 d = Vector3Subtract(p, spot);
            const double sq = d.x * d.x + d.y * d.y + d.z * d.z;
            if (sq <= bestSq) {
                bestSq = sq;
                best = site;
                if (at) { // the middle of the part's cells (the range above is still measured from the origin corner)
                    std::vector<std::pair<Int3, CellShape>> cells;
                    Plot::Footprint(part, cells);
                    Vector3 sum = { 0.0f, 0.0f, 0.0f };
                    for (const auto& c : cells) sum = Vector3Add(sum, Vector3{ c.first.x + 0.5f, c.first.y + 0.5f, c.first.z + 0.5f });
                    *at = DVec3(plot->toBody(Vector3Scale(sum, kCellSize / (float)cells.size())));
                }
            }
        }
    }
    return best;
}

bool Ritual_IsOpen() { return gWindowOpen; }
void Ritual_Close() { gWindowOpen = false; }

void Ritual_Update(Scene& world, float dt) {
    (void)dt;
    if (!Magic_Enabled()) { gWindowOpen = false; return; }
    std::string site;
    if (player.nearest && player.nearest->plots) site = Ritual_NearSite(*player.nearest->plots, player.nearest->toLocalD(player.position));
    if (!site.empty() && !PlayerInput_TextFocus() && IsKeyPressed(kRitualKey)) gWindowOpen = !gWindowOpen;
    if (site.empty()) gWindowOpen = false;
    else gSite = site;
}

void Ritual_DrawWindow(Scene& world) {
    if (!gWindowOpen) return;
    if (ImGui::Begin("Rituals", &gWindowOpen)) {
        for (const RitualDef& r : Ritual_All()) {
            if (!Ritual_Unlocked(r.id)) continue;
            ImGui::Text("%s", r.name.c_str());
            for (const auto& kv : r.reagents) ImGui::Text("%s %d/%d  ", kv.first.c_str(), inventory.count(kv.first), kv.second);
            ImGui::Text("Strain: %.0f", Ritual_Strain(r, kRitualPrecision));
            if (ImGui::Button("Start")) {
                std::string why;
                if (gNetRole == NetRole::Client && gNetClient) NetClient_Ritual(*gNetClient, r.id); // (#5443) the answer comes as a chat line
                else if (!Ritual_StartLocal(world, r.id, gSite, kRitualPrecision, why) && !why.empty()) GameUI_Toast(why.c_str());
            }
        }
        if (ImGui::IsKeyPressed(ImGuiKey_Escape)) gWindowOpen = false;
    }
    ImGui::End(); // also when Begin returns false (collapsed)
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "playersession.h"
#include "plots.h"
#include "weather.h"
#include "gameui.h"
#include <imgui_internal.h> // CurrentWindow (the Begin/End balance)

// A clean slate for the StartLocal tests: the daily record, the clock, the player's magic and health, and any weather a
// ritual or an earlier test held (a force and a ritual call both released). RAYLIBGAME_MAGIC is cleared by the same
// standard-library env calls magic.cpp's own test block uses.
static void Ritual_TestReset() {
    Teams_Reset(); // clears teams and the tome (Teams_Reset calls Tome_Reset)
    const int team = Teams_CreateSolo(PlayerId_Local(), "ritual test");
    Tome_Team(team).Grant("circle_rituals");
    gLastDay.clear();
    SetWorldTime(0.0);
    LocalSession().magic = MagicPlayerState{};
    LocalSession().survival.health = 100.0f;
    Weather_Force(-1);
    Weather_CallRitual(-1, 0.0f);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_MAGIC", "");
#else
    unsetenv("RAYLIBGAME_MAGIC");
#endif
}

// (#7029) restores the global inventory the StartLocal tests clear and refill, even on an early ASSERT return.
struct RitualInventoryGuard7029 {
    Inventory savedInventory;
    RitualInventoryGuard7029() : savedInventory(inventory) {}
    ~RitualInventoryGuard7029() { inventory = savedInventory; }
};

TEST(Ritual, Declarations) {
    EXPECT_TRUE(Ritual_All().empty()) << "the table is empty until a loader runs";
    EXPECT_EQ(Ritual_Find("x"), nullptr);
    EXPECT_EQ(Ritual_Find("purification"), nullptr) << "nothing loads the shipped table in this step";
}

TEST(Ritual, ShippedTableParses) {
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt";
    std::ifstream f("resources/data/rituals.txt");
    ASSERT_TRUE(f.is_open()) << "resources/data/rituals.txt";
    const std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::string err;
    ASSERT_TRUE(Ritual_LoadText(text, err)) << err;

    ASSERT_EQ(Ritual_All().size(), 2u);

    const RitualDef* p = Ritual_Find("purification");
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->name, "Purification");
    EXPECT_EQ(p->aspect, "aether");
    EXPECT_EQ(p->verb, "mend");
    EXPECT_EQ(p->effect, RitualEffect::CureBurden);
    EXPECT_EQ(p->amount, 50);
    EXPECT_FLOAT_EQ(p->duration, 0.0f);
    EXPECT_EQ(p->reagents, (std::vector<std::pair<std::string,int>>{ { "essence_aether", 8 }, { "essence_life", 8 }, { "essence_rot", 1 } }));
    EXPECT_FLOAT_EQ(p->strain, 10.0f);
    EXPECT_FALSE(p->daily);
    EXPECT_EQ(p->sites, (std::vector<std::string>{ "circle", "shrine" }));

    const RitualDef* w = Ritual_Find("weather_calling");
    ASSERT_NE(w, nullptr);
    EXPECT_EQ(w->name, "Weather Calling");
    EXPECT_EQ(w->aspect, "water");
    EXPECT_EQ(w->verb, "shape");
    EXPECT_EQ(w->effect, RitualEffect::Weather);
    EXPECT_EQ(w->amount, 2);            // rain
    EXPECT_FLOAT_EQ(w->duration, 600.0f);
    EXPECT_EQ(w->reagents, (std::vector<std::pair<std::string,int>>{ { "essence_air", 8 }, { "essence_water", 8 } }));
    EXPECT_FLOAT_EQ(w->strain, 15.0f);
    EXPECT_TRUE(w->daily);
}

TEST(Ritual, LoaderRejectsBadText) {
    ASSERT_TRUE(Tome_Load());
    std::ifstream f("resources/data/rituals.txt"); // load it here: a gtest shard may not run ShippedTableParses first
    const std::string shipped((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::string loadErr;
    ASSERT_TRUE(Ritual_LoadText(shipped, loadErr)) << loadErr;
    struct { const char* text; const char* contains; } cases[] = {
        { "ritual bad | Bad | effect frobnicate 5 | strain 1 | sites circle\n", "bad" },
        { "ritual bad | Bad | effect weather hurricane 10 | strain 1 | sites circle\n", "bad" },
        { "ritual bad | Bad | effect cure_burden 5 | strain 1 | sites circle temple\n", "bad" },
        { "ritual bad | Bad | effect cure_burden 5 | reagents essence_nonesuch 2 | strain 1 | sites circle\n", "bad" },
        { "set bogus 5\n", "set" },
        { "set range abc\n", "set" },
        { "set range 4\nset range 5\n", "set" },
        { "frobnicate x\n", "line" },
    };
    for (const auto& c : cases) {
        std::string err;
        EXPECT_FALSE(Ritual_LoadText(c.text, err)) << c.text;
        EXPECT_NE(err.find("rituals.txt line"), std::string::npos) << err;
        EXPECT_NE(err.find(c.contains), std::string::npos) << err;
    }
    EXPECT_EQ(Ritual_All().size(), 2u) << "a failed load left the table the shipped file loaded";
}

TEST(Ritual, CheckStartRules) {
    RitualDef r;
    r.id = "purification";
    r.sites = { "circle", "shrine" };
    r.reagents = { { "essence_aether", 8 }, { "essence_life", 8 } };
    r.strain = 10.0f;
    r.daily = false;
    const std::map<std::string, int> have = { { "essence_aether", 8 }, { "essence_life", 8 } };

    {
        const RitualCheck c = Ritual_CheckStart(r, "circle", true, 1, 0, have, 1.0f);
        EXPECT_TRUE(c.ok);
        EXPECT_EQ(c.why, "");
    }
    {
        const RitualCheck c = Ritual_CheckStart(r, "temple", true, 1, 0, have, 1.0f);
        EXPECT_FALSE(c.ok);
        EXPECT_NE(c.why.find("site"), std::string::npos) << c.why;
    }
    {
        const RitualCheck c = Ritual_CheckStart(r, "circle", false, 1, 0, have, 1.0f);
        EXPECT_FALSE(c.ok);
        EXPECT_NE(c.why.find("learned"), std::string::npos) << c.why;
    }
    {
        r.daily = true;
        const RitualCheck same = Ritual_CheckStart(r, "circle", true, 5, 5, have, 1.0f);
        EXPECT_FALSE(same.ok);
        EXPECT_NE(same.why.find("day"), std::string::npos) << same.why;
        const RitualCheck prev = Ritual_CheckStart(r, "circle", true, 5, 4, have, 1.0f);
        EXPECT_TRUE(prev.ok);
        r.daily = false;
    }
    {
        const std::map<std::string, int> onlyAether = { { "essence_aether", 8 } };
        const RitualCheck c = Ritual_CheckStart(r, "circle", true, 1, 0, onlyAether, 1.0f);
        EXPECT_FALSE(c.ok);
        EXPECT_NE(c.why.find("essence_life"), std::string::npos) << c.why;
    }
    {
        const std::map<std::string, int> shortLife = { { "essence_aether", 8 }, { "essence_life", 7 } };
        const RitualCheck c = Ritual_CheckStart(r, "circle", true, 1, 0, shortLife, 1.0f);
        EXPECT_FALSE(c.ok);
        EXPECT_NE(c.why.find("essence_life"), std::string::npos) << c.why;
    }
}

TEST(Ritual, StrainV1IgnoresPrecision) {
    RitualDef r;
    r.strain = 12.5f;
    EXPECT_FLOAT_EQ(Ritual_Strain(r, 1.0f), 12.5f);
    EXPECT_FLOAT_EQ(Ritual_Strain(r, 0.5f), 12.5f);
    EXPECT_FLOAT_EQ(Ritual_Strain(r, 1.5f), 12.5f);
    EXPECT_FLOAT_EQ(Ritual_Strain(r, 0.0f), 12.5f);
    EXPECT_FLOAT_EQ(Ritual_Strain(r, 99.0f), 12.5f) << "v1 returns def.strain; the [0.5, 1.5] clamp is for the later glyph step";
}

TEST(Ritual, StartLocalPurificationCuresAndCounts) {
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear(); // the 8 measures below are all this test's stock
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\nritual call | Call | effect weather rain 600 | reagents essence_air 8 | strain 15 | sites circle shrine | daily\n", err)) << err;

    LocalSession().inventory.add("essence_aether", 8);
    LocalSession().magic.burden = 60.0f;
    const double quests0 = QuestBook_CountOf("arcane_ritual");
    const int toasts0 = GameUI_TestToastCount();

    std::string why;
    EXPECT_TRUE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "puri", "circle", 1.0f, why)) << why;
    EXPECT_EQ(why, "");
    EXPECT_FLOAT_EQ(LocalSession().magic.burden, 12.0f) << "60 + 2 toll - 50 cure; a strain of 10 from 0 adds no burden";
    EXPECT_EQ(LocalSession().inventory.count("essence_aether"), 0);
    EXPECT_DOUBLE_EQ(QuestBook_CountOf("arcane_ritual"), quests0 + 1.0);
    EXPECT_EQ(GameUI_TestToastCount(), toasts0 + 1);
}

TEST(Ritual, StartLocalMarksRiteMilestone) {
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear(); // the 8 measures below are all this test's stock
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\nritual call | Call | effect weather rain 600 | reagents essence_air 8 | strain 15 | sites circle shrine | daily\n", err)) << err;
    LocalSession().inventory.add("essence_aether", 8);
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | rite puri | perform it | MAG\n", err)) << err;
    ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear();
    std::string why;
    ASSERT_TRUE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "puri", "circle", 1.0f, why)) << why;
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 1u);
    ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

TEST(Ritual, StartLocalRefusedOnJoinedClient) {
    RitualInventoryGuard7029 guard;
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear();
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\n", err)) << err;
    LocalSession().inventory.add("essence_aether", 8);
    const NetRole was = gNetRole;
    gNetRole = NetRole::Client;
    std::string why;
    EXPECT_FALSE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "puri", "circle", 1.0f, why));
    gNetRole = was;
    EXPECT_EQ(why, "rituals do not answer on a server yet");
    EXPECT_EQ(LocalSession().inventory.count("essence_aether"), 8);
    EXPECT_FLOAT_EQ(LocalSession().magic.strain, 0.0f);
}

TEST(Ritual, StartLocalBacklashConsumesNothing) {
    RitualInventoryGuard7029 guard;
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear(); // the 8 measures below are all this test's stock
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\nritual call | Call | effect weather rain 600 | reagents essence_air 8 | strain 15 | sites circle shrine | daily\n", err)) << err;

    LocalSession().inventory.add("essence_aether", 8);
    LocalSession().magic.strain = 95.0f;
    const double quests0 = QuestBook_CountOf("arcane_ritual");

    std::string why;
    EXPECT_FALSE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "puri", "circle", 1.0f, why)) << "the strain overflows";
    EXPECT_EQ(why, "backlash");
    EXPECT_FLOAT_EQ(LocalSession().survival.health, 60.0f) << "Burden_BacklashHealth(100, 100): a third of the max health";
    EXPECT_FLOAT_EQ(LocalSession().magic.strain, 50.0f);
    EXPECT_FLOAT_EQ(LocalSession().magic.pool, 0.0f);
    EXPECT_EQ(LocalSession().inventory.count("essence_aether"), 8) << "a backlash spends no reagent";
    EXPECT_DOUBLE_EQ(QuestBook_CountOf("arcane_ritual"), quests0);
}

TEST(Ritual, StartLocalMissingReagents) {
    RitualInventoryGuard7029 guard;
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear(); // the test adds nothing: an earlier test's leftovers must not pay for the reagents
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\nritual call | Call | effect weather rain 600 | reagents essence_air 8 | strain 15 | sites circle shrine | daily\n", err)) << err;

    EXPECT_EQ(LocalSession().inventory.count("essence_aether"), 0) << "nothing was added for this test";
    const double quests0 = QuestBook_CountOf("arcane_ritual");

    std::string why;
    EXPECT_FALSE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "puri", "circle", 1.0f, why));
    EXPECT_NE(why.find("essence_aether"), std::string::npos) << why;
    EXPECT_FLOAT_EQ(LocalSession().survival.health, 100.0f) << "nothing happened to the player";
    EXPECT_DOUBLE_EQ(QuestBook_CountOf("arcane_ritual"), quests0);
}

TEST(Ritual, StartLocalDailyLimit) {
    RitualInventoryGuard7029 guard;
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear(); // the 8 measures below are all this test's stock
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\nritual call | Call | effect weather rain 600 | reagents essence_air 8 | strain 15 | sites circle shrine | daily\n", err)) << err;

    LocalSession().inventory.add("essence_air", 8);
    ASSERT_EQ(LocalSession().inventory.count("essence_air"), 8) << "the 8 measures of air essence the call costs";

    std::string why;
    EXPECT_TRUE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "call", "shrine", 1.0f, why)) << why;
    EXPECT_EQ(LocalSession().inventory.count("essence_air"), 0) << "the call spent its 8 measures";
    Weather_Update(UnitTest::FieldOnlyScene(), 25.0f); // the call holds the weather at the player
    EXPECT_EQ(Weather_Here().kind, WeatherKind::Rain);
    LocalSession().inventory.add("essence_air", 8); // the stock the second call would pay from
    EXPECT_FALSE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "call", "shrine", 1.0f, why)) << "the daily ritual ran once today";
    EXPECT_NE(why.find("already done today"), std::string::npos) << why;
    EXPECT_EQ(LocalSession().inventory.count("essence_air"), 8) << "the refused second call spent nothing";
}

TEST(Ritual, StartLocalGatedByMagicEnv) {
    RitualInventoryGuard7029 guard;
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear(); // the 8 measures below are all this test's stock
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\nritual call | Call | effect weather rain 600 | reagents essence_air 8 | strain 15 | sites circle shrine | daily\n", err)) << err;

#ifdef _WIN32
    _putenv_s("RAYLIBGAME_MAGIC", "0"); // the C standard-library env calls, as magic.cpp's test block
#else
    setenv("RAYLIBGAME_MAGIC", "0", 1);
#endif
    LocalSession().inventory.add("essence_aether", 8);

    std::string why;
    EXPECT_FALSE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "puri", "circle", 1.0f, why));
    EXPECT_EQ(why, "magic is off");
    EXPECT_EQ(LocalSession().inventory.count("essence_aether"), 8) << "nothing was spent";
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_MAGIC", "");
#else
    unsetenv("RAYLIBGAME_MAGIC");
#endif
}

TEST(Ritual, UnlockedFollowsTomePage) {
    Ritual_TestReset();
    Tome_Load();
    const int team = Teams_Of(PlayerId_Local());
    ASSERT_GT(team, 0);
    EXPECT_TRUE(Ritual_Unlocked("purification")) << "the reset granted circle_rituals, which lists it";
    Tome_Team(team).pages.erase("circle_rituals");
    EXPECT_FALSE(Ritual_Unlocked("purification"));
}

TEST(Ritual, StartLocalRefusesLockedRitual) {
    RitualInventoryGuard7029 guard;
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear();
    Tome_Load();
    std::ifstream f("resources/data/rituals.txt");
    ASSERT_TRUE(f.is_open());
    const std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::string err;
    ASSERT_TRUE(Ritual_LoadText(text, err)) << err;
    Tome_Team(Teams_Of(PlayerId_Local())).pages.erase("circle_rituals");
    std::string why;
    EXPECT_FALSE(Ritual_StartLocal(UnitTest::FieldOnlyScene(), "purification", "circle", 1.0f, why));
    EXPECT_EQ(why, "not learned yet");
}

TEST(Ritual, UnlistedRitualIsFree) {
    RitualInventoryGuard7029 guard;
    Ritual_TestReset();
    UnitTest::EnsureItemDB();
    inventory.clear();
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\n", err)) << err;
    Tome_Team(Teams_Of(PlayerId_Local())).pages.erase("circle_rituals");
    EXPECT_TRUE(Ritual_Unlocked("puri")) << "an id on no page stays free";
    std::string why;
    Ritual_StartLocal(UnitTest::FieldOnlyScene(), "puri", "circle", 1.0f, why);
    EXPECT_EQ(why.find("not learned yet"), std::string::npos) << why;
}

TEST(Ritual, NearSiteFindsTheClosestCircleOrShrine) {
    PlotSet set;
    Plot* plot = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(plot, nullptr);
    ASSERT_GE(plot->place(Part{ PartType::TransmutationCircle, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(plot->place(Part{ PartType::Shrine, { 12, 0, 12 }, 0, 0 }), 0);

    EXPECT_EQ(Ritual_NearSite(set, DVec3(plot->toBody(Vector3{ 0.25f, 0.25f, 0.25f }))), "circle");
    EXPECT_EQ(Ritual_NearSite(set, DVec3(plot->toBody(Vector3{ 6.25f, 0.25f, 6.25f }))), "shrine");
    EXPECT_EQ(Ritual_NearSite(set, DVec3{ 500.0, 500.0, 500.0 }), "");
}

TEST(Ritual, WindowDrawsInsideAnImGuiFrame) {
    Ritual_TestReset();
    Tome_Load();
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual puri | Puri | effect cure_burden 50 | reagents essence_aether 8 | strain 10 | sites circle\n", err)) << err;
    // Headless ImGui context, as traderpanel.cpp's EscapeClosesPanel.
    ImGuiContext* prev = ImGui::GetCurrentContext();
    ImGuiContext* ctx = ImGui::CreateContext();
    ImGui::SetCurrentContext(ctx);
    ImGuiIO& io = ImGui::GetIO();
    io.DisplaySize = ImVec2(800.0f, 600.0f);
    io.DeltaTime = 1.0f / 60.0f;
    io.IniFilename = nullptr;
    io.BackendFlags |= ImGuiBackendFlags_RendererHasTextures;
    io.Fonts->AddFontDefault();

    gWindowOpen = true; // what the ';' key sets in Ritual_Update
    EXPECT_TRUE(Ritual_IsOpen());
    Ritual_Close();
    EXPECT_FALSE(Ritual_IsOpen()) << "main.cpp's Esc chain closes the window with this";
    gWindowOpen = true;
    for (const bool collapsed : { false, true }) {
        ImGui::NewFrame();
        ImGui::SetNextWindowCollapsed(collapsed);
        Ritual_DrawWindow(UnitTest::FieldOnlyScene());
        EXPECT_STREQ(ImGui::GetCurrentContext()->CurrentWindow->Name, "Debug##Default") << "Begin without End, collapsed " << collapsed;
        ImGui::Render();
    }
    EXPECT_TRUE(gWindowOpen);

    io.AddKeyEvent(ImGuiKey_Escape, true);
    ImGui::NewFrame();
    ImGui::SetNextWindowCollapsed(false);
    Ritual_DrawWindow(UnitTest::FieldOnlyScene());
    ImGui::Render();
    EXPECT_FALSE(gWindowOpen);

    ImGui::DestroyContext(ctx);
    ImGui::SetCurrentContext(prev);
}
#endif
