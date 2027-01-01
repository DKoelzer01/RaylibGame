#include "tome.h"

#include "magicsight.h"
#include "research.h"
#include "inventory.h"
#include "spelltokens.h"
#include "mana.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <sstream>

namespace {
std::vector<AspectDef> aspects;
std::map<std::string, std::map<std::string, int>> sources; // type -> aspect -> amount
std::vector<TomePage> pages;
std::map<int, TomeState> teams;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
std::vector<std::string> Fields(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream fs(line);
    for (std::string f; std::getline(fs, f, '|');) out.push_back(Trim(f));
    return out;
}
std::vector<std::string> Words(const std::string& s) {
    std::vector<std::string> out;
    std::istringstream in(s);
    for (std::string w; in >> w;) if (w != "-") out.push_back(w);
    return out;
}
std::string ReadFile(const char* path) {
    std::ifstream f(path);
    if (!f) return {};
    std::stringstream ss; ss << f.rdbuf();
    return ss.str();
}
}

bool Aspects_LoadText(const std::string& text, std::string& error) {
    std::vector<AspectDef> outA;
    std::map<std::string, std::map<std::string, int>> outS;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const auto f = Fields(line);
        if (f[0].rfind("aspect ", 0) == 0 && f.size() >= 2) {
            AspectDef a;
            a.id = Trim(f[0].substr(7));
            a.name = f[1];
            for (size_t k = 2; k < f.size(); ++k) {
                if (f[k].rfind("latin ", 0) == 0) a.latin = Trim(f[k].substr(6));
                else if (f[k].rfind("colour ", 0) == 0) a.colour = (unsigned)strtoul(f[k].c_str() + 7, nullptr, 16);
            }
            outA.push_back(a);
        } else if (f[0].rfind("of ", 0) == 0 && f.size() >= 2) {
            auto& m = outS[Trim(f[0].substr(3))];
            std::istringstream ps(f[1]);
            for (std::string part; std::getline(ps, part, ',');) {
                std::istringstream ws(part);
                std::string id; int n = 0;
                if (!(ws >> id >> n) || n <= 0) { error = "aspects.txt line " + std::to_string(lineNo) + ": '" + Trim(part) + "' is not '<aspect> <n>'"; return false; }
                m[id] += n;
            }
        } else { error = "aspects.txt line " + std::to_string(lineNo) + ": not an aspect or of line"; return false; }
    }
    aspects = std::move(outA);
    sources = std::move(outS);
    return true;
}

bool Tome_LoadText(const std::string& text, std::string& error) {
    std::vector<TomePage> out;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const auto f = Fields(line);
        if (f.size() < 2 || f[0].rfind("page ", 0) != 0) { error = "tome.txt line " + std::to_string(lineNo) + ": not a page line"; return false; }
        TomePage p;
        p.id = Trim(f[0].substr(5));
        p.name = f[1];
        for (size_t k = 2; k < f.size(); ++k) {
            std::istringstream fs(f[k]);
            std::string key; fs >> key;
            std::string rest; std::getline(fs, rest); rest = Trim(rest);
            if (key == "latin") p.latin = rest;
            else if (key == "branch") p.branch = rest;
            else if (key == "text") p.text = rest;
            else if (key == "needs") p.needs = Words(rest);
            else if (key == "research") p.research = Words(rest);
            else if (key == "unlocks") p.unlocks = Words(rest);
            else if (key == "burden") p.minBurden = (float)atof(rest.c_str()); // (#1255)
            else if (key == "cost") {
                const auto w = Words(rest);
                if (w.size() % 2) { error = "tome.txt line " + std::to_string(lineNo) + ": cost is '<aspect> <n> ...'"; return false; }
                for (size_t i = 0; i + 1 < w.size(); i += 2) p.cost[w[i]] += atoi(w[i + 1].c_str());
            } else if (key == "effect") {
                std::istringstream es(rest);
                std::string what; es >> what;
                if (what == "sight_tier") es >> p.sightTier;
                else if (what == "through_rock") p.throughRock = true;
                else { error = "tome.txt line " + std::to_string(lineNo) + ": unknown effect '" + what + "'"; return false; }
            } else { error = "tome.txt line " + std::to_string(lineNo) + ": unknown field '" + key + "'"; return false; }
        }
        if (p.id.empty()) { error = "tome.txt line " + std::to_string(lineNo) + ": a page without an id"; return false; }
        out.push_back(std::move(p));
    }
    pages = std::move(out);
    return true;
}

bool Tome_Load(const char* aspectsPath, const char* tomePath) {
    std::string error;
    const std::string a = ReadFile(aspectsPath), t = ReadFile(tomePath);
    if (a.empty() || t.empty()) { printf("tome: cannot read %s or %s\n", aspectsPath, tomePath); return false; }
    if (!Aspects_LoadText(a, error) || !Tome_LoadText(t, error)) { printf("tome: %s\n", error.c_str()); return false; }
    const std::string problems = Tome_Validate();
    if (!problems.empty()) printf("tome: %s", problems.c_str());
    return true;
}

const std::vector<AspectDef>& Aspects_All() { return aspects; }
const AspectDef* Aspects_Find(const std::string& id) { for (const AspectDef& a : aspects) if (a.id == id) return &a; return nullptr; }
const std::map<std::string, int>* Aspects_Of(const std::string& type) { auto it = sources.find(type); return it == sources.end() ? nullptr : &it->second; }
const std::map<std::string, std::map<std::string, int>>& Aspects_Sources() { return sources; } // (#1254)
const std::vector<TomePage>& Tome_Pages() { return pages; }
const TomePage* Tome_Find(const std::string& id) { for (const TomePage& p : pages) if (p.id == id) return &p; return nullptr; }

std::string Tome_Validate() {
    std::string out;
    std::set<std::string> ids;
    for (const AspectDef& a : aspects) if (!ids.insert(a.id).second) out += "aspect " + a.id + ": the id is used twice\n";
    for (const auto& [type, m] : sources) {
        if (type.find(':') == std::string::npos) out += "of " + type + ": a type is <kind>:<id>\n";
        for (const auto& [id, n] : m) if (!Aspects_Find(id)) out += "of " + type + ": no aspect '" + id + "'\n";
    }
    ids.clear();
    for (const TomePage& p : pages) {
        if (!ids.insert(p.id).second) out += "page " + p.id + ": the id is used twice\n";
        for (const auto& [id, n] : p.cost) if (!Aspects_Find(id)) out += "page " + p.id + ": costs '" + id + "', no such aspect\n";
        for (const std::string& d : p.needs) if (!Tome_Find(d)) out += "page " + p.id + ": needs '" + d + "', no such page\n";
        if (!Research_Nodes().empty())
            for (const std::string& r : p.research) if (!Research_Find(r)) out += "page " + p.id + ": needs research '" + r + "', no such node\n";
        if (!SpellTokens_All().empty()) // (#2595) "spell:<token id>" unlocks a spell part
            for (const std::string& u : p.unlocks)
                if (u.rfind("spell:", 0) == 0 && SpellTokens_Find(u.substr(6)) < 0) out += "page " + p.id + ": unlocks '" + u + "', no such spell token\n";
    }
    for (const ResearchNode& n : Research_Nodes())
        if (!n.tome.empty() && !Tome_Find(n.tome)) out += "research " + n.id + ": needs tome page '" + n.tome + "', no such page\n";
    std::map<std::string, int> mark;
    std::function<bool(const TomePage&)> visit = [&](const TomePage& p) {
        int& m = mark[p.id];
        if (m == 2) return true;
        if (m == 1) return false;
        m = 1;
        for (const std::string& d : p.needs) if (const TomePage* q = Tome_Find(d)) if (!visit(*q)) { out += "page " + p.id + ": a cycle through " + d + "\n"; return false; }
        m = 2;
        return true;
    };
    for (const TomePage& p : pages) visit(p);
    return out;
}

std::string TomeState::Text() const {
    if (pages.empty()) return {};
    std::string s = "pages";
    for (const std::string& p : pages) s += " " + p;
    return s + "\n";
}
bool TomeState::FromText(const std::string& text) {
    pages.clear(); ++version;
    std::istringstream in(text);
    bool any = false;
    for (std::string line; std::getline(in, line);) {
        std::istringstream ls(line);
        std::string key; if (!(ls >> key) || key != "pages") continue;
        for (std::string w; ls >> w;) { pages.insert(w); any = true; }
    }
    return any;
}
TomeState& Tome_Team(int team) { return teams[team]; }
void Tome_Reset() { teams.clear(); }
std::string Tome_TeamText(int team) { auto it = teams.find(team); return it == teams.end() ? std::string() : it->second.Text(); }
void Tome_SetTeamText(int team, const std::string& text) { teams[team].FromText(text); }

void Tome_GrantStudy(MagicPlayerState& me, const std::string& type, float value) {
    const auto* m = Aspects_Of(type);
    if (!m || value <= 0.0f) return;
    for (const auto& [id, n] : *m) me.aspects[id] += value * (float)n;
}

bool Tome_CanUnlock(const TomeState& team, const MagicPlayerState& me, const ResearchState& research, const TomePage& p, std::string* why) {
    auto no = [&](const std::string& w) { if (why) *why = w; return false; };
    if (team.Has(p.id)) return no("the team has it");
    if (me.burden < p.minBurden) return no("it shows only to the burdened"); // (#1255)
    for (const std::string& d : p.needs) if (!team.Has(d)) { const TomePage* q = Tome_Find(d); return no("needs the page " + (q ? q->name : d)); }
    for (const std::string& r : p.research) if (!research.Done(r)) { const ResearchNode* n = Research_Find(r); return no("needs the research " + (n ? n->name : r)); }
    for (const auto& [id, n] : p.cost) {
        const auto it = me.aspects.find(id);
        const float have = it == me.aspects.end() ? 0.0f : it->second;
        if (have + 1e-4f < (float)n) { const AspectDef* a = Aspects_Find(id); return no("needs " + std::to_string(n) + " " + (a ? a->name : id)); }
    }
    return true;
}

bool Tome_Unlock(TomeState& team, MagicPlayerState& me, const ResearchState& research, const std::string& page) {
    const TomePage* p = Tome_Find(page);
    if (!p || !Tome_CanUnlock(team, me, research, *p)) return false;
    for (const auto& [id, n] : p->cost) {
        float& have = me.aspects[id];
        have = std::max(0.0f, have - (float)n);
        if (have <= 1e-4f) me.aspects.erase(id);
    }
    team.Grant(p->id);
    return true;
}

bool Tome_ServerUnlock(int team, MagicPlayerState& me, const std::string& page) {
    if (team <= 0 || page.empty() || page.size() > 32) return false;
    TomeState& tome = Tome_Team(team);
    if (!Tome_Unlock(tome, me, Research_Team(team), page)) return false;
    Tome_ApplyEffects(tome, me);
    return true;
}

void Tome_ApplyEffects(const TomeState& team, MagicPlayerState& me) {
    for (const std::string& id : team.pages)
        if (const TomePage* p = Tome_Find(id)) {
            if (p->sightTier >= 0) me.sightTier = std::max(me.sightTier, p->sightTier);
            if (p->throughRock) me.throughRock = true;
            if (p->id == "first_sight") me.sight = true; // a teammate's first find teaches the whole team (pages per team)
        }
}

bool Tome_ResearchAllowed(const ResearchNode& n, const TomeState& team) { return n.tome.empty() || team.Has(n.tome); }

bool Tome_Unlocked(const TomeState& team, const std::string& key) {
    bool listed = false;
    for (const TomePage& p : pages)
        if (std::find(p.unlocks.begin(), p.unlocks.end(), key) != p.unlocks.end()) { if (team.Has(p.id)) return true; listed = true; }
    return !listed;   // on no page: always available (a spell's root, touch, self, burn; every ordinary machine)
}

const TomePage* Tome_PageFor(const std::string& key) {
    for (const TomePage& p : pages)
        if (std::find(p.unlocks.begin(), p.unlocks.end(), key) != p.unlocks.end()) return &p;
    return nullptr;
}

bool Tome_MachineAllowed(const TomeState& team, const std::string& item) { return Tome_Unlocked(team, "machine:" + item); }

bool Tome_RecipeAllowed(const TomeState& team, const std::string& output) {
    return Tome_Unlocked(team, "recipe:" + output) && Tome_Unlocked(team, "machine:" + output);
}

bool SpellTokens_Unlocked(const TomeState& team, const std::string& token, bool all) {
    return all || Tome_Unlocked(team, "spell:" + token);
}

bool Tome_SpendItem(const TomeState& team, MagicPlayerState& me, Inventory& inv, const std::string& item) {
    if (!team.Has("research_table") || !Aspects_Of("item:" + item) || inv.count(item) <= 0) return false;
    if (!inv.remove(item, 1)) return false;
    Tome_GrantStudy(me, "item:" + item, 1.0f);
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1251): the shipped tables, studies give aspects, pages cost them, the research cross link ----
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "inventory.h"

TEST(Tome, TheShippedTablesLoadAndValidate) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(Mana_Load()); // the whole token table: an earlier test may have left a partial one
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt and tome.txt (tests run from the repo root)";
    EXPECT_EQ(Tome_Validate(), "");
    EXPECT_EQ(Aspects_All().size(), 17u) << "the doc's 17 aspects to start";
    ASSERT_NE(Tome_Find("first_sight"), nullptr) << "discovery's page, and research's resonance tuning needs it";
    EXPECT_NE(Aspects_Of("node:storm"), nullptr);
    for (const char* k : { "earth", "water", "fire", "air", "storm", "shard", "aether" })
        EXPECT_NE(Aspects_Of(std::string("node:") + k), nullptr) << "every first-slice node kind can be studied: " << k;
}

TEST(Tome, EveryItemWithAspectsExists) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Tome_Load());
    ItemDB withMagic;
    ASSERT_TRUE(withMagic.load("resources/data/items.txt", "resources/data/recipes.txt"));
    withMagic.loadExtra("resources/data/magic_items.txt");
    for (const char* t : { "item:iron_ingot", "item:quartz", "item:resonant_crystal", "item:oak_log" }) EXPECT_NE(Aspects_Of(t), nullptr) << t;
    // Every "of item:" line names a real item (magic items included).
    std::string text = ReadFile("resources/data/aspects.txt");
    std::istringstream in(text);
    for (std::string line; std::getline(in, line);) {
        line = Trim(line);
        if (line.rfind("of item:", 0) != 0) continue;
        const std::string id = Trim(Fields(line)[0].substr(8));
        EXPECT_NE(withMagic.find(id), nullptr) << "aspects.txt names an unknown item: " << id;
    }
}

TEST(Tome, RarityShardsGiveScalingCrystalAspects) {
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt and tome.txt (tests run from the repo root)";
    int prev = 0;
    for (const char* id : { "shard_uncommon", "shard_rare", "shard_epic", "shard_mythic", "shard_ancient" }) {
        const auto* m = Aspects_Of(std::string("item:") + id);
        ASSERT_NE(m, nullptr) << id << ": no 'of item:' line";
        const auto it = m->find("crystal");
        ASSERT_NE(it, m->end()) << id << ": no crystal aspect";
        EXPECT_GT(it->second, prev) << id << ": crystal must scale with rarity";
        prev = it->second;
    }
}

TEST(Tome, ValidationCatchesBadTables) {
    std::string error;
    ASSERT_TRUE(Aspects_LoadText("aspect a | A\naspect a | A again\nof item:x | a 1, b 2\nof nokind | a 1\n", error)) << error;
    ASSERT_TRUE(Tome_LoadText("page p | P | needs q\npage q | Q | needs p | cost zz 3\npage r | R | needs missing\n", error)) << error;
    const std::string v = Tome_Validate();
    EXPECT_NE(v.find("used twice"), std::string::npos) << v;
    EXPECT_NE(v.find("no aspect 'b'"), std::string::npos) << v;
    EXPECT_NE(v.find("<kind>:<id>"), std::string::npos) << v;
    EXPECT_NE(v.find("cycle"), std::string::npos) << v;
    EXPECT_NE(v.find("no such aspect"), std::string::npos) << v;
    EXPECT_NE(v.find("no such page"), std::string::npos) << v;
    EXPECT_FALSE(Tome_LoadText("page x | X | colour red\n", error)) << "an unknown field is refused";
    EXPECT_FALSE(Tome_LoadText("page x | X | cost a\n", error)) << "a cost needs amounts";
    EXPECT_FALSE(Aspects_LoadText("of item:x | a two\n", error));
    ASSERT_TRUE(Tome_Load()); // (the shipped tables back)
}

TEST(Tome, StudiesGiveAspectsAndPagesSpendThem) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(Tome_Load());
    MagicPlayerState me;
    TomeState team;
    ResearchState research;
    team.pages.insert("first_sight");
    const TomePage* wider = Tome_Find("wider_sight");
    ASSERT_TRUE(wider);
    std::string why;
    EXPECT_FALSE(Tome_CanUnlock(team, me, research, *wider, &why));
    EXPECT_NE(why.find("needs"), std::string::npos);
    // Study air nodes and torches' light... until the cost is met: full value the first time, half after.
    for (int i = 0; i < 4; ++i) Tome_GrantStudy(me, "node:air", 1.0f);      // air 12, motion 4
    for (int i = 0; i < 2; ++i) Tome_GrantStudy(me, "item:torch", 1.0f);    // light 4, fire 2
    for (int i = 0; i < 2; ++i) Tome_GrantStudy(me, "item:wool", 1.0f);     // order 2
    EXPECT_FLOAT_EQ(me.aspects["air"], 12.0f);
    EXPECT_TRUE(Tome_CanUnlock(team, me, research, *wider, &why)) << why;
    EXPECT_TRUE(Tome_Unlock(team, me, research, "wider_sight"));
    EXPECT_TRUE(team.Has("wider_sight"));
    EXPECT_FLOAT_EQ(me.aspects["air"], 6.0f) << "the cost is spent";
    EXPECT_EQ(me.aspects.count("light"), 0u) << "spent to nothing: gone";
    EXPECT_FALSE(Tome_Unlock(team, me, research, "wider_sight")) << "once per team";
    // Effects reach every member through the team's pages.
    MagicPlayerState mate;
    Tome_ApplyEffects(team, mate);
    EXPECT_TRUE(mate.sight) << "the team's First Sight teaches its members";
    EXPECT_EQ(mate.sightTier, 1);
    // A page that needs research: Insight needs the LV generator (and research's mana dynamo needs Insight).
    const TomePage* insight = Tome_Find("insight");
    ASSERT_TRUE(insight);
    team.pages.insert("research_table");
    for (const auto& [id, n] : insight->cost) me.aspects[id] = 99.0f;
    EXPECT_FALSE(Tome_CanUnlock(team, me, research, *insight, &why));
    EXPECT_NE(why.find("research"), std::string::npos) << why;
    research.done.insert("lv_power");
    EXPECT_TRUE(Tome_CanUnlock(team, me, research, *insight, &why)) << why;
}

TEST(Tome, ResearchNeedsItsTomePage) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(Tome_Load());
    const ResearchNode* tuning = Research_Find("resonance_tuning");
    ASSERT_TRUE(tuning);
    TomeState team;
    EXPECT_FALSE(Tome_ResearchAllowed(*tuning, team)) << "resonance tuning needs First Sight (the Factory doc)";
    team.pages.insert("first_sight");
    EXPECT_TRUE(Tome_ResearchAllowed(*tuning, team));
    const ResearchNode* steam = Research_Find("steam_power");
    ASSERT_TRUE(steam);
    EXPECT_TRUE(Tome_ResearchAllowed(*steam, TomeState{})) << "no page needed elsewhere";
}

TEST(Tome, SpendingAnItemNeedsTheResearchTablePage) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Tome_Load());
    TomeState team;
    MagicPlayerState me;
    Inventory inv;
    inv.add("iron_ingot", 2);
    EXPECT_FALSE(Tome_SpendItem(team, me, inv, "iron_ingot")) << "no research table page";
    EXPECT_EQ(inv.count("iron_ingot"), 2);
    team.pages.insert("research_table");
    EXPECT_TRUE(Tome_SpendItem(team, me, inv, "iron_ingot"));
    EXPECT_EQ(inv.count("iron_ingot"), 1) << "one unit spent";
    EXPECT_FLOAT_EQ(me.aspects["metal"], 3.0f) << "its aspects in full";
    EXPECT_FLOAT_EQ(me.aspects["order"], 1.0f);
    EXPECT_FALSE(Tome_SpendItem(team, me, inv, "copper_ingot")) << "none carried";
    inv.add("rocket_pack", 1);
    if (itemDB.find("rocket_pack")) { EXPECT_FALSE(Tome_SpendItem(team, me, inv, "rocket_pack")) << "made of nothing known"; }
}

TEST(Tome, ATeamsPagesRoundTrip) {
    TomeState a; a.pages = { "first_sight", "wider_sight" };
    TomeState b;
    ASSERT_TRUE(b.FromText(a.Text()));
    EXPECT_EQ(b.pages, a.pages);
    Tome_Reset();
    Tome_SetTeamText(4, a.Text());
    EXPECT_EQ(Tome_TeamText(4), a.Text());
    EXPECT_EQ(Tome_TeamText(5), "");
}

TEST(Tome, LockedSpellTokensAreOnExactlyOnePage) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(Tome_Load());
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    EXPECT_EQ(Tome_Validate(), "") << "every spell: unlock names a real token";
    for (const SpellToken& t : SpellTokens_All()) {
        int pagesListing = 0;
        for (const TomePage& p : Tome_Pages())
            if (std::find(p.unlocks.begin(), p.unlocks.end(), "spell:" + t.id) != p.unlocks.end()) ++pagesListing;
        const bool free = t.id == "root" || t.id == "touch" || t.id == "self" || t.id == "burn";
        EXPECT_EQ(pagesListing, free ? 0 : 1) << t.id;
    }
}

TEST(Tome, ASpellPartIsUsableWhenNoPageListsItOrTheTeamOwnsOne) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(Tome_Load());
    TomeState team;
    EXPECT_TRUE(SpellTokens_Unlocked(team, "burn", false)) << "on no page: a wand's starter always casts";
    EXPECT_TRUE(SpellTokens_Unlocked(team, "touch", false));
    EXPECT_FALSE(SpellTokens_Unlocked(team, "heal", false));
    EXPECT_FALSE(SpellTokens_Unlocked(team, "chill", false));
    EXPECT_TRUE(SpellTokens_Unlocked(team, "chill", true)) << "creative and RAYLIBGAME_MAGIC_ALL open everything";
    team.pages.insert("spellcraft");
    EXPECT_TRUE(SpellTokens_Unlocked(team, "heal", false));
    EXPECT_FALSE(SpellTokens_Unlocked(team, "chill", false)) << "another page";
    team.pages.insert("cold_and_light");
    EXPECT_TRUE(SpellTokens_Unlocked(team, "chill", false));
    EXPECT_TRUE(SpellTokens_Unlocked(team, "light", false));
}

// (#1348) The magic machines and recipes follow the tome's pages (tome.txt "unlocks machine:<item> recipe:<output>").
TEST(Tome, AMachineOrRecipeAPageListsNeedsThePage) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(Tome_Load());
    TomeState team;
    EXPECT_TRUE(Tome_MachineAllowed(team, "stone_pickaxe")) << "no page lists it: free";
    EXPECT_TRUE(Tome_RecipeAllowed(team, "stone_pickaxe"));
    EXPECT_FALSE(Tome_MachineAllowed(team, "research_table"));
    EXPECT_FALSE(Tome_MachineAllowed(team, "mana_siphon"));
    EXPECT_FALSE(Tome_RecipeAllowed(team, "mana_jar")) << "the siphon page lists the jar recipe";
    EXPECT_FALSE(Tome_RecipeAllowed(team, "mana_siphon")) << "crafting a machine's item needs its page too";
    ASSERT_NE(Tome_PageFor("machine:mana_siphon"), nullptr);
    EXPECT_EQ(Tome_PageFor("machine:mana_siphon")->id, "siphon");
    EXPECT_EQ(Tome_PageFor("machine:stone_pickaxe"), nullptr);
    team.pages.insert("research_table");
    EXPECT_TRUE(Tome_MachineAllowed(team, "research_table"));
    EXPECT_FALSE(Tome_MachineAllowed(team, "mana_siphon")) << "another page";
    team.pages.insert("siphon");
    EXPECT_TRUE(Tome_MachineAllowed(team, "mana_siphon"));
    EXPECT_TRUE(Tome_RecipeAllowed(team, "mana_jar"));
    EXPECT_TRUE(Tome_RecipeAllowed(team, "mana_siphon"));
}

TEST(Tome, ValidationCatchesAnUnknownSpellUnlock) {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    std::string error;
    ASSERT_TRUE(Aspects_LoadText("aspect a | A\n", error)) << error;
    ASSERT_TRUE(Tome_LoadText("page p | P | unlocks spell:heal spell:nonsense\n", error)) << error;
    const std::string v = Tome_Validate();
    EXPECT_NE(v.find("spell:nonsense"), std::string::npos) << v;
    EXPECT_EQ(v.find("spell:heal"), std::string::npos) << v;
    ASSERT_TRUE(Tome_Load());
}

TEST(Tome, EveryUnlockedRecipeIsAnItem) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Tome_Load());
    ItemDB withMagic;
    ASSERT_TRUE(withMagic.load("resources/data/items.txt", "resources/data/recipes.txt"));
    withMagic.loadExtra("resources/data/magic_items.txt");
    for (const TomePage& p : Tome_Pages())
        for (const std::string& u : p.unlocks)
            if (u == "recipe:wand" || u == "recipe:staff" || u == "recipe:scepter")
                EXPECT_NE(withMagic.find(u.substr(7)), nullptr) << p.id << " unlocks " << u;
}

// (#2592) The server's unlock: a page the player can buy bumps the team's version and spends the aspects; a page that costs
// more than they hold, whose prerequisite page isn't written, that is unknown or already written changes nothing.
TEST(Tome, TheServersUnlockBumpsTheVersionAndRefusesWhatCannotBeBought) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(Tome_Load());
    Tome_Reset(); Research_Reset();
    MagicPlayerState me;
    const int team = 9;
    TomeState& tome = Tome_Team(team);
    EXPECT_EQ(tome.version, 0u);
    // the cost of Wider Sight is on the table; it needs First Sight
    const TomePage* wider = Tome_Find("wider_sight");
    ASSERT_TRUE(wider);
    for (const auto& [id, n] : wider->cost) me.aspects[id] = (float)n;
    EXPECT_FALSE(Tome_ServerUnlock(team, me, "wider_sight")) << "its prerequisite page isn't written";
    EXPECT_EQ(tome.version, 0u) << "a refusal doesn't bump the version";
    EXPECT_FALSE(tome.Has("wider_sight"));
    tome.Grant("first_sight");
    const uint32_t v1 = tome.version;
    EXPECT_GT(v1, 0u) << "a grant bumps the version";
    EXPECT_FALSE(tome.Grant("first_sight")) << "an owned page isn't a change";
    EXPECT_EQ(tome.version, v1);
    MagicPlayerState poor;
    EXPECT_FALSE(Tome_ServerUnlock(team, poor, "wider_sight")) << "the aspects are short";
    EXPECT_EQ(tome.version, v1);
    EXPECT_FALSE(Tome_ServerUnlock(team, me, "no_such_page"));
    EXPECT_FALSE(Tome_ServerUnlock(team, me, std::string(40, 'a'))) << "an id over 32 characters";
    EXPECT_FALSE(Tome_ServerUnlock(0, me, "wider_sight")) << "no team";
    EXPECT_EQ(tome.version, v1);
    EXPECT_TRUE(Tome_ServerUnlock(team, me, "wider_sight"));
    EXPECT_TRUE(tome.Has("wider_sight"));
    EXPECT_GT(tome.version, v1) << "an unlock bumps the version";
    EXPECT_EQ(me.sightTier, 1) << "its effect applies to the unlocker";
    EXPECT_FALSE(Tome_ServerUnlock(team, me, "wider_sight")) << "once per team";
    EXPECT_EQ(Tome_Team(10).version, 0u) << "another team's version is its own";
    Tome_Reset();
}
#endif
