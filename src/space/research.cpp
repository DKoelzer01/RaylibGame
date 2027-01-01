#include "research.h"
#include "skills.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <sstream>

namespace {
std::vector<ResearchNode> nodes;
std::map<int, ResearchState> teams;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
int NeedUnits(const ResearchNode& n) { return std::max(1, (int)std::lround(n.units * (double)WorldLengthFactor())); } // (#4284) the preset scales the node's cost
void Finish(ResearchState& s, const std::string& id) {
    s.progress.erase(id);
    s.boosted.erase(id);
    s.done.insert(id);
    s.queue.erase(std::remove(s.queue.begin(), s.queue.end(), id), s.queue.end());
}
std::vector<std::string> Words(const std::string& s) {
    std::vector<std::string> out;
    std::istringstream in(s);
    for (std::string w; in >> w;) if (w != "-") out.push_back(w);
    return out;
}
// (#3770) "T<tier>-<TRACK>-<n>" (TRACK: TEC, MAG, EXP, CIV); false: not an id.
bool MilestoneIdParse(const std::string& s, int& tier, int& line) {
    if (s.empty() || s[0] != 'T') return false;
    const size_t first = s.find('-');
    if (first == std::string::npos) return false;
    const size_t second = s.find('-', first + 1);
    if (second == std::string::npos || s.find('-', second + 1) != std::string::npos) return false; // exactly two '-'
    const std::string track = s.substr(first + 1, second - first - 1);
    if (track != "TEC" && track != "MAG" && track != "EXP" && track != "CIV") return false;
    const std::string tierPart = s.substr(1, first - 1), linePart = s.substr(second + 1);
    if (tierPart.empty() || linePart.empty()) return false;
    for (char c : tierPart) if (!std::isdigit((unsigned char)c)) return false;
    for (char c : linePart) if (!std::isdigit((unsigned char)c)) return false;
    tier = atoi(tierPart.c_str());
    line = atoi(linePart.c_str());
    return true;
}
}

const char* Research_PackOfTier(int tier) {
    static const char* kPacks[] = { "steam_pack", "lv_pack", "mv_pack", "hv_pack", "rocket_pack" };
    return tier >= 3 && tier <= 7 ? kPacks[tier - 3] : "";
}

bool Research_LoadText(const std::string& text, std::string& error) {
    std::vector<ResearchNode> out;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> fields;
        { std::istringstream fs(line); for (std::string f; std::getline(fs, f, '|');) fields.push_back(Trim(f)); }
        if (fields.size() < 2 || fields[0].rfind("node ", 0) != 0) { error = "research.txt line " + std::to_string(lineNo) + ": not a node line"; return false; }
        ResearchNode n;
        n.id = Trim(fields[0].substr(5));
        n.name = fields[1];
        for (size_t k = 2; k < fields.size(); ++k) {
            const std::string& f = fields[k];
            std::istringstream fs(f);
            std::string key; fs >> key;
            std::string rest; std::getline(fs, rest); rest = Trim(rest);
            if (key == "tier") n.tier = atoi(rest.c_str());
            else if (key == "core") n.core = true;
            else if (key == "branch") { n.core = false; n.line = rest; }
            else if (key == "units") n.units = std::max(1, atoi(rest.c_str()));
            else if (key == "time") n.unitSeconds = (float)atof(rest.c_str());
            else if (key == "packs") n.packs = Words(rest);
            else if (key == "needs") n.needs = Words(rest);
            else if (key == "unlocks") n.unlocks = Words(rest);
            else if (key == "tome") n.tome = rest;
            else { error = "research.txt line " + std::to_string(lineNo) + ": unknown field '" + key + "'"; return false; }
        }
        if (n.id.empty()) { error = "research.txt line " + std::to_string(lineNo) + ": a node without an id"; return false; }
        out.push_back(std::move(n));
    }
    nodes = std::move(out);
    return true;
}

bool Research_Load(const char* path) {
    std::ifstream f(path);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!Research_LoadText(ss.str(), error)) { printf("research: %s\n", error.c_str()); return false; }
    const std::string problems = Research_Validate();
    if (!problems.empty()) printf("research: %s", problems.c_str());
    return true;
}

const std::vector<ResearchNode>& Research_Nodes() { return nodes; }
const ResearchNode* Research_Find(const std::string& id) {
    for (const ResearchNode& n : nodes) if (n.id == id) return &n;
    return nullptr;
}

std::string Research_Validate() {
    std::string out;
    std::set<std::string> ids;
    for (const ResearchNode& n : nodes) {
        if (!ids.insert(n.id).second) out += "node " + n.id + ": the id is used twice\n";
        if (n.tier < 3 || n.tier > 7) out += "node " + n.id + ": tier " + std::to_string(n.tier) + " (research is tiers 3-7)\n";
        if (n.core && !n.tome.empty()) out += "node " + n.id + ": a core node needs a tome page\n";
        bool ownPack = false;
        for (const std::string& p : n.packs) {
            int pt = 0;
            for (int t = 3; t <= 7; ++t) if (p == Research_PackOfTier(t)) pt = t;
            if (!pt) out += "node " + n.id + ": '" + p + "' is no research pack\n";
            else if (pt > n.tier) out += "node " + n.id + ": needs " + p + ", a later tier's pack\n";
            ownPack = ownPack || pt == n.tier;
        }
        if (!ownPack) out += "node " + n.id + ": its tier's pack (" + Research_PackOfTier(n.tier) + ") is not among its packs\n";
        for (const std::string& d : n.needs) {
            const ResearchNode* p = Research_Find(d);
            if (!p) out += "node " + n.id + ": needs '" + d + "', no such node\n";
            else if (p->tier > n.tier) out += "node " + n.id + ": needs " + d + " of a later tier\n";
        }
    }
    // Cycles: a depth-first walk over the prerequisites.
    std::map<std::string, int> mark; // 1 on the path, 2 finished
    std::function<bool(const ResearchNode&)> visit = [&](const ResearchNode& n) {
        int& m = mark[n.id];
        if (m == 2) return true;
        if (m == 1) return false;
        m = 1;
        for (const std::string& d : n.needs) if (const ResearchNode* p = Research_Find(d)) if (!visit(*p)) { out += "node " + n.id + ": a prerequisite cycle through " + d + "\n"; return false; }
        m = 2;
        return true;
    };
    for (const ResearchNode& n : nodes) visit(n);
    return out;
}

std::string ResearchState::Text() const {
    std::string s;
    if (!done.empty()) { s += "done"; for (const std::string& d : done) s += " " + d; s += "\n"; }
    if (!queue.empty()) { s += "queue"; for (const std::string& q : queue) s += " " + q; s += "\n"; }
    for (const auto& [id, units] : progress) if (units > 0) s += "progress " + id + " " + std::to_string(units) + "\n";
    for (const auto& [id, units] : boosted) if (units > 0) s += "boosted " + id + " " + std::to_string(units) + "\n"; // (#3666)
    if (insight > 0.0) { char b[64]; snprintf(b, sizeof b, "insight %.3f\n", insight); s += b; }
    for (const auto& [tier, line] : milestoneDone) { // (#1271) lines met; (#3770) trailing fields via gMilestoneSaveFields (""/unset: old form)
        s += "milestone " + std::to_string(tier) + " " + std::to_string(line);
        if (gMilestoneSaveFields) s += gMilestoneSaveFields(tier, line);
        s += "\n";
    }
    for (const auto& [id, n] : killCounts) if (n > 0) s += "killcount " + id + " " + std::to_string(n) + "\n"; // (#3770)
    if (ladderMigrated) s += "ladder_migrated\n"; // (#1272)
    return s;
}

bool ResearchState::FromText(const std::string& text) {
    *this = ResearchState{};
    std::istringstream in(text);
    bool any = false;
    for (std::string line; std::getline(in, line);) {
        std::istringstream ls(line);
        std::string key; if (!(ls >> key)) continue;
        if (key == "done") { for (std::string w; ls >> w;) done.insert(w); any = true; }
        else if (key == "queue") { for (std::string w; ls >> w;) queue.push_back(w); any = true; }
        else if (key == "progress") { std::string id; int u = 0; if (ls >> id >> u && u > 0) { progress[id] = u; any = true; } }
        else if (key == "boosted") { std::string id; int u = 0; if (ls >> id >> u && u > 0) { boosted[id] = u; any = true; } }
        else if (key == "killcount") { std::string id; int n = 0; if (ls >> id >> n && n > 0) { killCounts[id] = n; any = true; } } // (#3770)
        else if (key == "insight") { ls >> insight; any = true; }
        else if (key == "milestone") { // (#1271) (#3770)
            int t = 0, l = 0;
            if (ls >> t >> l) {
                std::string id;
                for (std::string w; ls >> w;) if (id.empty() && MilestoneIdParse(w, t, l)) id = w;
                milestoneDone.insert({ t, l }); any = true;
            }
        }
        else if (key == "ladder_migrated") { ladderMigrated = true; any = true; } // (#1272)
    }
    return any;
}

bool Research_CanStart(const ResearchState& s, const ResearchNode& n) {
    if (s.Done(n.id)) return false;
    for (const std::string& d : n.needs) if (!s.Done(d)) return false;
    return true;
}

ResearchSight Research_Sight(const ResearchState& s, const ResearchNode& n, int teamTier) {
    if (s.Done(n.id) || n.tier <= teamTier) return ResearchSight::Full;
    if (n.tier == teamTier + 1) return ResearchSight::NameOnly;
    return ResearchSight::Hidden;
}

bool Research_QueueAction(ResearchState& s, ResearchQueueOp op, const std::string& node, int teamTier) {
    const auto it = std::find(s.queue.begin(), s.queue.end(), node);
    switch (op) {
    case ResearchQueueOp::Add: {
        const ResearchNode* n = Research_Find(node);
        if (!n || s.Done(node) || it != s.queue.end() || s.queue.size() >= kResearchQueueMax) return false;
        if (Research_Sight(s, *n, teamTier) != ResearchSight::Full) return false; // (a node the team can't see the cost of)
        s.queue.push_back(node);
        return true;
    }
    case ResearchQueueOp::Remove:
        if (it == s.queue.end()) return false;
        s.queue.erase(it);
        return true;
    case ResearchQueueOp::Up:
        if (it == s.queue.end() || it == s.queue.begin()) return false;
        std::iter_swap(it, it - 1);
        return true;
    }
    return false;
}

void Research_Merge(const ResearchState& from, ResearchState& into) {
    into.done.insert(from.done.begin(), from.done.end());
    into.milestoneDone.insert(from.milestoneDone.begin(), from.milestoneDone.end()); // (#1271)
    into.ladderMigrated = into.ladderMigrated || from.ladderMigrated;
    for (const auto& [id, units] : from.progress) {
        if (into.done.count(id)) continue;
        int& u = into.progress[id];
        u = std::max(u, units);
    }
    for (auto it = into.progress.begin(); it != into.progress.end();) it = into.done.count(it->first) ? into.progress.erase(it) : std::next(it);
    into.queue.erase(std::remove_if(into.queue.begin(), into.queue.end(), [&](const std::string& q) { return into.done.count(q) > 0; }), into.queue.end());
    for (const auto& [id, units] : from.boosted) { int& u = into.boosted[id]; u = std::max(u, units); } // (#3666)
    for (const auto& [id, n] : from.killCounts) { int& u = into.killCounts[id]; u = std::max(u, n); } // (#3770) max, not sum
    for (auto it = into.boosted.begin(); it != into.boosted.end();) it = into.done.count(it->first) ? into.boosted.erase(it) : std::next(it);
    into.insight = std::max(into.insight, from.insight);
}

const ResearchNode* Research_HeadFor(const ResearchState& s, int maxTier) {
    for (const std::string& id : s.queue) {
        const ResearchNode* n = Research_Find(id);
        if (n && n->tier <= maxTier && Research_CanStart(s, *n)) return n;
    }
    return nullptr;
}

std::vector<std::string> Research_AddUnits(ResearchState& s, int tier, int units) {
    std::vector<std::string> done;
    while (units > 0) {
        const ResearchNode* n = nullptr;
        for (const std::string& id : s.queue)
            if (const ResearchNode* q = Research_Find(id); q && q->tier == tier && Research_CanStart(s, *q)) { n = q; break; }
        if (!n) break; // (nothing of that tier queued any more: the units are spent, as a lab's packs were)
        int& have = s.progress[n->id];
        const int need = NeedUnits(*n);
        const int take = std::min(units, need - have);
        have += take; units -= take;
        if (have >= need) {
            Finish(s, n->id);
            done.push_back(n->name);
        }
    }
    return done;
}

int Research_Boost(ResearchState& s, const std::string& id, int units) {
    const ResearchNode* n = Research_Find(id);
    if (!n || s.Done(id) || units <= 0) return 0;
    const int need = NeedUnits(*n);
    const auto it = s.boosted.find(id);
    const int had = it == s.boosted.end() ? 0 : it->second;
    const auto at = s.progress.find(id);
    const int have = at == s.progress.end() ? 0 : at->second;
    const int take = std::min({ units, (int)(need * kResearchBoostShare) - had, need - have });
    if (take <= 0) return 0;
    s.boosted[id] = had + take;
    s.progress[id] = have + take;
    if (have + take >= need) Finish(s, id);
    return take;
}

std::vector<std::string> Research_AddInsight(ResearchState& s, double units) {
    std::vector<std::string> done;
    if (!(units > 0.0)) return done;
    s.insight = std::min(kInsightPoolMax, s.insight + units);
    const std::vector<std::string> queued = s.queue; // (a node done leaves s.queue)
    for (const std::string& id : queued) {
        const ResearchNode* n = Research_Find(id);
        if (!n || !Research_CanStart(s, *n)) continue;
        s.insight -= Research_Boost(s, id, (int)s.insight);
        if (s.Done(id)) done.push_back(n->name);
    }
    return done;
}

int Research_GrantNote(ResearchState& s, const std::string& id, int units) {
    const ResearchNode* n = Research_Find(id);
    if (!n || s.Done(id) || units <= 0) return 0;
    const int need = NeedUnits(*n);
    const int cap = (int)(need * (n->core ? 0.25 : 0.5)); // (#1614 Q6) notes contribute at most this fraction
    int& have = s.progress[id];
    const auto b = s.boosted.find(id); // (#3666) boosts have their own cap; they don't use up the notes'
    const int own = have - (b == s.boosted.end() ? 0 : b->second);
    const int take = std::max(0, std::min({ units, cap - own, need - have }));
    have += take;
    return take;
}

std::string ResearchNote_NodeFor(const std::string& item) {
    static const std::string kSuffix = "_note";
    if (item.size() <= kSuffix.size() || item.compare(item.size() - kSuffix.size(), kSuffix.size(), kSuffix) != 0) return "";
    const std::string id = item.substr(0, item.size() - kSuffix.size());
    return Research_Find(id) ? id : std::string();
}
int ResearchNote_Units(const std::string& node) {
    const ResearchNode* n = Research_Find(node);
    return n ? std::max(2, (int)std::lround(n->units * 0.1)) : 0;
}
int Research_GrantNoteItem(ResearchState& s, const std::string& item) {
    const std::string id = ResearchNote_NodeFor(item);
    return id.empty() ? 0 : Research_GrantNote(s, id, ResearchNote_Units(id));
}

ResearchState& Research_Team(int team) { return teams[team]; }
void Research_Reset() { teams.clear(); }
std::string Research_TeamText(int team) { auto it = teams.find(team); return it == teams.end() ? std::string() : it->second.Text(); }
void Research_SetTeamText(int team, const std::string& text) { teams[team].FromText(text); }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1030): the node table, the state's save lines, sight and the join rule ----
#include <gtest/gtest.h>
#include "researchgate.h"
#include "tome.h"

TEST(Research, TheShippedTableLoadsAndValidates) {
    ASSERT_TRUE(Research_Load()) << "resources/data/research.txt (tests run from the repo root)";
    EXPECT_GT(Research_Nodes().size(), 40u);
    EXPECT_EQ(Research_Validate(), "");
    for (int t = 3; t <= 7; ++t) {
        int core = 0;
        for (const ResearchNode& n : Research_Nodes()) core += n.tier == t && n.core;
        EXPECT_GT(core, 0) << "tier " << t << " has core nodes (its milestone needs them)";
    }
}

TEST(Research, MagitechMachinesNeedBothRoutes) {
    ASSERT_TRUE(Research_Load()) << "resources/data/research.txt (tests run from the repo root)";
    auto hasNeed = [](const ResearchNode* n, const std::string& id) {
        if (!n) return false;
        for (const std::string& d : n->needs) if (d == id) return true;
        return false;
    };
    const ResearchNode* dynamo = Research_Find("mana_dynamo");
    EXPECT_TRUE(hasNeed(dynamo, "resonance_tuning")) << "mana_dynamo keeps its magic prerequisite";
    EXPECT_TRUE(hasNeed(dynamo, "lv_power")) << "mana_dynamo also needs the LV tech route";
    const ResearchNode* alchemy = Research_Find("alchemy");
    EXPECT_TRUE(hasNeed(alchemy, "mana_dynamo")) << "alchemy keeps its magic prerequisite";
    EXPECT_TRUE(hasNeed(alchemy, "mv_power")) << "alchemy (mana mixer, infusion coil) also needs the MV tech route";
    const ResearchNode* chamber = Research_Find("transmutation_chamber");
    EXPECT_TRUE(hasNeed(chamber, "alchemy")) << "transmutation_chamber keeps its magic prerequisite";
    EXPECT_TRUE(hasNeed(chamber, "mv_power")) << "transmutation_chamber (LV and MV) also needs the MV tech route";
    EXPECT_EQ(Research_Validate(), "") << "the new prerequisites create no cycle or later-tier need";
    ASSERT_TRUE(Tome_Load()) << "resources/data/aspects.txt and tome.txt";
    const TomePage* distillery = Tome_Find("distillery");
    ASSERT_NE(distillery, nullptr);
    bool hasLv = false;
    for (const std::string& r : distillery->research) if (r == "lv_power") hasLv = true;
    EXPECT_TRUE(hasLv) << "the distillery page needs the LV tech route";
}

TEST(Research, ValidationCatchesBadTables) {
    std::string error;
    ASSERT_TRUE(Research_LoadText(
        "node a | A | tier 3 | core | packs steam_pack | needs b\n"
        "node b | B | tier 3 | core | packs steam_pack | needs a\n"            // a cycle
        "node c | C | tier 3 | core | packs lv_pack | needs d\n"              // a later pack, a missing node
        "node e | E | tier 4 | core | packs steam_pack lv_pack | tome page\n" // a core node with a tome page
        "node f | F | tier 3 | branch magic | packs steam_pack | needs g\n"
        "node g | G | tier 5 | core | packs mv_pack\n",                        // f needs a later tier
        error)) << error;
    const std::string v = Research_Validate();
    EXPECT_NE(v.find("cycle"), std::string::npos) << v;
    EXPECT_NE(v.find("a later tier's pack"), std::string::npos);
    EXPECT_NE(v.find("no such node"), std::string::npos);
    EXPECT_NE(v.find("tome page"), std::string::npos);
    EXPECT_NE(v.find("of a later tier"), std::string::npos);
    EXPECT_FALSE(Research_LoadText("node x | X | colour red\n", error)) << "an unknown field is refused";
    Research_Load(); // (the shipped table back for the other tests)
}

TEST(Research, StateRoundTripsThroughItsSaveLines) {
    ResearchState s;
    s.done = { "steam_power", "wire_drawing" };
    s.queue = { "vacuum_tube", "electricity" };
    s.progress["vacuum_tube"] = 12;
    s.insight = 3.5;
    ResearchState back;
    ASSERT_TRUE(back.FromText(s.Text()));
    EXPECT_EQ(back.done, s.done);
    EXPECT_EQ(back.queue, s.queue);
    EXPECT_EQ(back.progress.at("vacuum_tube"), 12);
    EXPECT_DOUBLE_EQ(back.insight, 3.5);
    Research_Reset();
    Research_SetTeamText(7, s.Text());
    EXPECT_EQ(Research_TeamText(7), s.Text()) << "a team's block survives the record";
}

// (#3770) A milestone save line carries its id and latch flag; a line without them (an old save) loads as before.
TEST(Research, MilestoneIdsRoundTripAndOldSavesLoad) {
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | deliver steel_plate 50 | p\n    milestone | build lab_node | b | TEC | persistent\n", error)) << error;
    ResearchState s; s.milestoneDone = { { 3, 0 }, { 3, 1 } };
    const std::string text = s.Text();
    EXPECT_NE(text.find("milestone 3 0 T3-TEC-0 latch\n"), std::string::npos) << text;
    EXPECT_NE(text.find("milestone 3 1 T3-TEC-1 persistent\n"), std::string::npos) << text;
    ResearchState back; ASSERT_TRUE(back.FromText(text)); EXPECT_EQ(back.milestoneDone, s.milestoneDone);
    ResearchState old; ASSERT_TRUE(old.FromText("milestone 3 0\nmilestone 3 1\n")); EXPECT_EQ(old.milestoneDone, s.milestoneDone) << "an old save loads as before";
    ResearchState moved; ASSERT_TRUE(moved.FromText("milestone 3 0 T3-TEC-1 latch\n")); EXPECT_EQ(moved.milestoneDone, (std::set<std::pair<int, int>>{ { 3, 1 } })) << "the id wins over the fields";
    ResearchState junk; ASSERT_TRUE(junk.FromText("milestone 3 1 T3-XXX-9 xyz\n")); EXPECT_EQ(junk.milestoneDone, (std::set<std::pair<int, int>>{ { 3, 1 } })) << "an unparseable id leaves the fields";
    Research_Reset(); Research_SetTeamText(6, text); EXPECT_EQ(Research_TeamText(6), text);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3770) Credited kills save as killcount lines and merge by max; old saves without them load unchanged.
TEST(Research, KillCountsRoundTripAndMerge) {
    ResearchState s; s.killCounts = { { "tunnel_lurker", 2 }, { "any", 3 } };
    ResearchState back; ASSERT_TRUE(back.FromText(s.Text()));
    EXPECT_EQ(back.killCounts, s.killCounts);
    ResearchState old; ASSERT_TRUE(old.FromText("milestone 3 0\n")); EXPECT_TRUE(old.killCounts.empty()) << "an old save has no killCounts";
    ResearchState into; into.killCounts = { { "any", 2 } };
    ResearchState from; from.killCounts = { { "any", 5 }, { "thornback", 1 } };
    Research_Merge(from, into);
    EXPECT_EQ(into.killCounts["any"], 5);
    EXPECT_EQ(into.killCounts["thornback"], 1);
}

TEST(Research, StartSightAndTheJoinRule) {
    ASSERT_TRUE(Research_Load());
    const ResearchNode* vac = Research_Find("vacuum_tube");
    const ResearchNode* circuits = Research_Find("basic_circuits");
    const ResearchNode* aluminium = Research_Find("aluminium");
    ASSERT_TRUE(vac && circuits && aluminium);
    ResearchState s;
    EXPECT_FALSE(Research_CanStart(s, *vac)) << "wire drawing first";
    s.done.insert("wire_drawing");
    EXPECT_TRUE(Research_CanStart(s, *vac));
    // Sight at tier 3 (decided): tier 3 in full, tier 4 names only, tier 5 hidden.
    EXPECT_EQ(Research_Sight(s, *vac, 3), ResearchSight::Full);
    EXPECT_EQ(Research_Sight(s, *circuits, 3), ResearchSight::NameOnly);
    EXPECT_EQ(Research_Sight(s, *aluminium, 3), ResearchSight::Hidden);
    // A joiner's research goes to the team: done the union, progress the larger (dropped once done), the team's queue kept.
    ResearchState team; team.done = { "steam_power" }; team.queue = { "wire_drawing", "steelmaking" }; team.progress["steelmaking"] = 4;
    ResearchState joiner; joiner.done = { "wire_drawing" }; joiner.progress["steelmaking"] = 9; joiner.progress["vacuum_tube"] = 2; joiner.insight = 2.0;
    Research_Merge(joiner, team);
    EXPECT_TRUE(team.Done("steam_power") && team.Done("wire_drawing"));
    EXPECT_EQ(team.progress.at("steelmaking"), 9);
    EXPECT_EQ(team.progress.at("vacuum_tube"), 2);
    EXPECT_EQ(team.queue, std::vector<std::string>{ "steelmaking" }) << "a node now done leaves the queue";
    EXPECT_DOUBLE_EQ(team.insight, 2.0);
}

// (#1193) A lab runs the first queued node it can; units go to the queued node of their tier; a node done leaves the queue.
TEST(Research, LabsRunTheQueueHeadTheyCanAndUnitsFinishNodes) {
    ASSERT_TRUE(Research_Load());
    ResearchState s;
    s.done = { "steam_power", "wire_drawing", "vacuum_tube", "electricity" };
    s.queue = { "aluminium", "basic_circuits", "steelmaking" }; // tier 5 (not startable yet: needs electrolysis), 4, 3
    const ResearchNode* lv = Research_HeadFor(s, 4);
    ASSERT_TRUE(lv);
    EXPECT_EQ(lv->id, "basic_circuits") << "an LV lab skips the tier 5 node and takes the next it can";
    s.queue = { "steelmaking" };
    const int units = Research_Find("steelmaking")->units;
    EXPECT_TRUE(Research_AddUnits(s, 3, units - 1).empty());
    EXPECT_EQ(s.progress.at("steelmaking"), units - 1);
    const auto done = Research_AddUnits(s, 3, 5);
    ASSERT_EQ(done.size(), 1u);
    EXPECT_TRUE(s.Done("steelmaking"));
    EXPECT_TRUE(s.queue.empty() && s.progress.empty()) << "done: out of the queue (the extra units are spent)";
    EXPECT_TRUE(Research_AddUnits(s, 4, 3).empty()) << "units of a tier nothing queued needs change nothing";
    EXPECT_EQ(Research_HeadFor(s, 7), nullptr);
}

// (#4284) The world length preset scales a node's unit cost.
TEST(Research, LengthPresetScalesNodeUnits) {
    ASSERT_TRUE(Research_Load());
    const ResearchNode* node = Research_Find("wire_drawing");
    ASSERT_TRUE(node);
    ASSERT_EQ(node->units, 20);
    struct Preset { WorldLength length; int need; };
    const Preset presets[] = { { WorldLength::Long, 30 }, { WorldLength::Normal, 20 }, { WorldLength::Short, 12 } };
    for (const Preset& p : presets) {
        World_SetLength(p.length);
        const int need = p.need;
        ResearchState s; s.queue = { "wire_drawing" };
        EXPECT_TRUE(Research_AddUnits(s, 3, need - 1).empty());
        EXPECT_EQ(s.progress.at("wire_drawing"), need - 1) << "one unit short pays nothing";
        EXPECT_TRUE(s.done.empty());
        const auto done = Research_AddUnits(s, 3, 1);
        ASSERT_EQ(done.size(), 1u) << "the last unit finishes it";
        EXPECT_TRUE(s.Done("wire_drawing"));
    }
    World_SetLength(WorldLength::Normal);
}

TEST(Research, NotesGrantUnitsUpToTheirFractionOfANode) {
    ASSERT_TRUE(Research_Load());
    ResearchState s;
    auto G = Research_GrantNote;
    // branch "steam_assembler" (tier 3, units 30)
    EXPECT_EQ(G(s, "steam_assembler", 999), 15);
    EXPECT_EQ(s.progress.at("steam_assembler"), 15);
    EXPECT_FALSE(s.Done("steam_assembler")) << "notes never finish a node";
    EXPECT_EQ(G(s, "steam_assembler", 5), 0) << "at the cap";
    // core "wire_drawing" (tier 3, units 20)
    EXPECT_EQ(G(s, "wire_drawing", 999), 5) << "25% of 20";
    EXPECT_EQ(s.progress.at("wire_drawing"), 5);
    s.progress["steam_assembler"] = 20;
    EXPECT_EQ(G(s, "steam_assembler", 10), 0) << "progress past the cap";
    EXPECT_EQ(G(s, "no_such_node", 5), 0);
    s.done.insert("wire_drawing");
    EXPECT_EQ(G(s, "wire_drawing", 5), 0) << "done node";
    EXPECT_EQ(G(s, "steam_assembler", 0), 0) << "zero units";
    EXPECT_TRUE(s.queue.empty());
}

// (#3666) One cap for all boosts: insight and a cache boost together give a node at most 25% of its units.
TEST(Research, BoostsAndInsightShareOneCapPerNode) {
    ASSERT_TRUE(Research_Load());
    ResearchState s;
    s.queue = { "wire_drawing" }; // tier 3, 20 units: the cap is 5
    EXPECT_EQ(Research_Boost(s, "wire_drawing", 3), 3);
    EXPECT_TRUE(Research_AddInsight(s, 4.5).empty());
    EXPECT_EQ(s.progress.at("wire_drawing"), 5) << "3 from the boost, 2 from insight";
    EXPECT_DOUBLE_EQ(s.insight, 2.5) << "the rest stays in the pool";
    EXPECT_EQ(Research_Boost(s, "wire_drawing", 5), 0) << "at the cap";
    ResearchState back;
    ASSERT_TRUE(back.FromText(s.Text()));
    EXPECT_EQ(back.boosted, s.boosted) << "the cap survives a save";
    EXPECT_EQ(Research_Boost(back, "wire_drawing", 5), 0);
    Research_AddInsight(s, 1000.0);
    EXPECT_DOUBLE_EQ(s.insight, kInsightPoolMax) << "the pool is bounded";
    s.queue.push_back("steam_power");
    Research_AddInsight(s, 1.0);
    EXPECT_EQ(s.progress.at("steam_power"), 5) << "the next queued node takes its share";
    EXPECT_FALSE(s.Done("steam_power") || s.Done("wire_drawing"));
    // Labs are exempt from the cap, and a boost can give a node its last units.
    s.queue = { "wire_drawing" };
    Research_AddUnits(s, 3, 15);
    EXPECT_TRUE(s.Done("wire_drawing"));
    EXPECT_EQ(s.boosted.count("wire_drawing"), 0u) << "a done node keeps no ledger";
    s.queue = { "electricity" }; // 40 units, needs steam_power and wire_drawing: not startable
    s.insight = 0.0;
    Research_AddInsight(s, 2.0);
    EXPECT_EQ(s.progress.count("electricity"), 0u);
    s.done.insert("steam_power");
    s.progress["electricity"] = 38;
    EXPECT_EQ(Research_AddInsight(s, 1.0).size(), 1u);
    EXPECT_TRUE(s.Done("electricity"));
}

// (#3666) Units from a boost or insight do not count against the notes' own cap.
TEST(Research, ABoostedNodeStillTakesItsNotes) {
    ASSERT_TRUE(Research_Load());
    ResearchState s; // core "wire_drawing": 20 units, both caps are 5
    EXPECT_EQ(Research_Boost(s, "wire_drawing", 999), 5);
    EXPECT_EQ(Research_GrantNote(s, "wire_drawing", 999), 5);
    EXPECT_EQ(s.progress.at("wire_drawing"), 10);
    EXPECT_EQ(Research_GrantNote(s, "wire_drawing", 999), 0) << "at the notes' cap";
    s.progress["wire_drawing"] = 19;
    s.boosted["wire_drawing"] = 19;
    EXPECT_EQ(Research_GrantNote(s, "wire_drawing", 999), 1) << "no more than the node still needs";
}

// (#1614) Note ids name nodes; a note grants 10% of the node's units, up to Research_GrantNote's cap.
TEST(Research, NoteItemsNameNodesAndGrantTheirUnits) {
    ASSERT_TRUE(Research_Load());
    EXPECT_EQ(ResearchNote_NodeFor("wire_drawing_note"), "wire_drawing");
    EXPECT_EQ(ResearchNote_NodeFor("not_a_node_note"), "");
    EXPECT_EQ(ResearchNote_Units("wire_drawing"), 2) << "10% of 20, at least 2";
    ResearchState s;
    EXPECT_EQ(Research_GrantNoteItem(s, "wire_drawing_note"), 2);
    EXPECT_EQ(Research_GrantNoteItem(s, "wire_drawing_note"), 2);
    EXPECT_EQ(Research_GrantNoteItem(s, "wire_drawing_note"), 1) << "the 25% cap of a 20-unit core node";
    EXPECT_EQ(s.progress["wire_drawing"], 5);
    EXPECT_EQ(Research_GrantNoteItem(s, "wire_drawing_note"), 0) << "at the cap";
    EXPECT_FALSE(s.Done("wire_drawing")) << "notes never finish a node";
    EXPECT_EQ(Research_GrantNoteItem(s, "not_a_note"), 0);
}

// (#1886) The queue changes the tab makes, and a host takes from a client: only what the team may queue.
TEST(Research, QueueActionsCheckWhatTheTeamMayQueue) {
    ASSERT_TRUE(Research_Load());
    ResearchState s;
    s.done = { "steam_power" };
    using Op = ResearchQueueOp;
    EXPECT_TRUE(Research_QueueAction(s, Op::Add, "wire_drawing", 3));
    EXPECT_TRUE(Research_QueueAction(s, Op::Add, "steelmaking", 3));
    EXPECT_FALSE(Research_QueueAction(s, Op::Add, "steelmaking", 3)) << "already queued";
    EXPECT_FALSE(Research_QueueAction(s, Op::Add, "steam_power", 3)) << "done";
    EXPECT_FALSE(Research_QueueAction(s, Op::Add, "basic_circuits", 3)) << "the next tier is names only";
    EXPECT_FALSE(Research_QueueAction(s, Op::Add, "aluminium", 3)) << "hidden";
    EXPECT_FALSE(Research_QueueAction(s, Op::Add, "no_such_node", 3));
    EXPECT_TRUE(Research_QueueAction(s, Op::Add, "basic_circuits", 4)) << "in full at tier 4";
    EXPECT_EQ(s.queue, (std::vector<std::string>{ "wire_drawing", "steelmaking", "basic_circuits" }));
    EXPECT_TRUE(Research_QueueAction(s, Op::Up, "basic_circuits", 3));
    EXPECT_FALSE(Research_QueueAction(s, Op::Up, "wire_drawing", 3)) << "the head can't move up";
    EXPECT_EQ(s.queue, (std::vector<std::string>{ "wire_drawing", "basic_circuits", "steelmaking" }));
    EXPECT_TRUE(Research_QueueAction(s, Op::Remove, "wire_drawing", 3));
    EXPECT_FALSE(Research_QueueAction(s, Op::Remove, "wire_drawing", 3)) << "not queued";
    EXPECT_EQ(s.queue, (std::vector<std::string>{ "basic_circuits", "steelmaking" }));
    EXPECT_FALSE(Research_QueueAction(s, (Op)9, "steelmaking", 3)) << "an unknown op (a bad message)";
}

#include "playerrecord.h"
// The state rides in the world file with its team (team_research ... team_research_end) and comes back on load.
TEST(Research, ATeamsResearchIsSavedWithTheTeam) {
    Teams_Reset();
    const std::string me = PlayerId_New();
    const int team = Teams_CreateSolo(me, "testers");
    ASSERT_GT(team, 0);
    ResearchState& s = Research_Team(team);
    s.done = { "steam_power" }; s.queue = { "steelmaking" }; s.progress["steelmaking"] = 5;
    const std::string want = s.Text();
    const std::string path = "unit_research_teams.tmp";
    { FILE* f = fopen(path.c_str(), "w"); ASSERT_TRUE(f); Teams_Save(f, "", nullptr); fclose(f); }
    Teams_Reset();
    EXPECT_EQ(Research_TeamText(team), "") << "a reset forgets it";
    FILE* f = fopen(path.c_str(), "r");
    ASSERT_TRUE(f);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) Teams_LoadLine(tok, f, "");
    fclose(f);
    std::remove(path.c_str());
    EXPECT_EQ(Research_TeamText(team), want);
    Teams_Reset();
}
#endif
