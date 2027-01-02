#include "researchgate.h"
#include "researchtab.h"
#include "magic.h"
#include "tome.h"
#include "factory.h"
#include "net.h"
#include "simclock.h"
#include "terraintool.h"
#include "inventory.h"
#include "gameui.h"
#include "menus.h"      // settings.showToasts
#include "survival.h"
#include "recipebook.h"
#include "disassembly.h"
#include "civmilestones.h"
#include "skills.h"
#include "ritual.h"
#include <algorithm>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <unordered_map>

// Research gating and tier milestones (#1271 L1). See researchgate.h.

namespace {
int gateOn = -1; // -1: not read yet (RAYLIBGAME_LADDER)
int selectedTeam = 0;

// recipe output / machine item -> the node that unlocks it, rebuilt when the node table changes
struct Index { const void* data = nullptr; size_t size = 0; std::unordered_map<std::string, const ResearchNode*> recipe, machine; } index;
const Index& Idx() {
    const std::vector<ResearchNode>& nodes = Research_Nodes();
    if (index.data != (const void*)nodes.data() || index.size != nodes.size()) {
        index = Index{};
        index.data = nodes.data(); index.size = nodes.size();
        for (const ResearchNode& n : nodes)
            for (const std::string& u : n.unlocks) {
                if (u.rfind("recipe:", 0) == 0) index.recipe.emplace(u.substr(7), &n);
                else if (u.rfind("machine:", 0) == 0) index.machine.emplace(u.substr(8), &n);
            }
    }
    return index;
}

std::map<int, TierMilestone> milestones;
std::set<int> milestoneGateTiers; // (#3770) tiers whose gate line says milestones

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
const char* const kFinds[] = { "coal_seam", "crystal_sample", "vent_sample", "seafloor_survey", "moon_survey", "sounding_rocket", "luna_sample" };
bool KnownFind(const std::string& f) { for (const char* k : kFinds) if (f == k) return true; return false; }
} // namespace

bool ResearchGate_On() {
    if (gateOn < 0) { const char* e = getenv("RAYLIBGAME_LADDER"); gateOn = e && e[0] == '0' ? 0 : 1; } // (#1271 L6b) on; RAYLIBGAME_LADDER=0: off
    return gateOn == 1;
}
void ResearchGate_SetOn(bool on) { gateOn = on ? 1 : 0; }

const ResearchNode* ResearchGate_NodeForRecipe(const std::string& output) {
    const Index& ix = Idx();
    auto it = ix.recipe.find(output);
    return it == ix.recipe.end() ? nullptr : it->second;
}

const ResearchNode* ResearchGate_NodeForPart(PartType t) {
    const Index& ix = Idx();
    for (const char* name : { PartCostItem(t), PartMachineName(t) }) {
        if (!name) continue;
        auto it = ix.machine.find(name);
        if (it != ix.machine.end()) return it->second;
    }
    return nullptr;
}

bool ResearchGate_RecipeAllowed(const ResearchState& s, const std::string& output) {
    if (!ResearchGate_On()) return true;
    const ResearchNode* n = ResearchGate_NodeForRecipe(output);
    if (!n) n = Idx().machine.count(output) ? Idx().machine.at(output) : nullptr; // crafting a machine's item: its machine node
    return !n || s.Done(n->id);
}

bool ResearchGate_PartAllowed(const ResearchState& s, PartType t) {
    if (!ResearchGate_On()) return true;
    const ResearchNode* n = ResearchGate_NodeForPart(t);
    return !n || s.Done(n->id);
}

void ResearchGate_SelectTeam(int team) { selectedTeam = team; }
int ResearchGate_SelectedTeam() { return selectedTeam; }

const ResearchNode* ResearchGate_NodeForMachineItem(const std::string& item) {
    const Index& ix = Idx();
    auto it = ix.machine.find(item);
    return it == ix.machine.end() ? nullptr : it->second;
}

void CheckThroughput(); // (#1271 L6b-2, below)
void ResearchGate_Update() {
    if (gNetRole == NetRole::Client) return; // (the server's factory runs the machines)
    static double next = 0.0;
    static std::vector<std::string> sent;
    static bool sentOnce = false;
    const double now = SimTime();
    if (next - now > 1.0) next = now;
    if (now < next) return;
    next = now + 0.5;
    CivMilestones_Update(now);
    static double nextThroughput = 0.0;
    if (now >= nextThroughput || nextThroughput - now > 20.0) { nextThroughput = now + 10.0; if (ResearchGate_On()) CheckThroughput(); } // (#1271 L6b-2)
    std::vector<std::string> locked;
    if ((ResearchGate_On() || Magic_Enabled()) && !terrainTool.creative) { // (creative: every machine recipe)
        const ResearchState& team = ResearchGate_Team();
        for (const Factory::RecipeInfo& r : Factory::RecipeList())
            for (const auto& o : r.out)
                if ((ResearchGate_On() && !ResearchGate_RecipeAllowed(team, o.first)) || ResearchGate_TomeBlocksRecipe(o.first)) locked.push_back(o.first); // (#1348: the tome's pages too)
        std::sort(locked.begin(), locked.end());
        locked.erase(std::unique(locked.begin(), locked.end()), locked.end());
    }
    if (sentOnce && locked == sent) return;
    sentOnce = true;
    sent = locked;
    Factory::SetLockedOutputs(locked);
}

std::string ResearchGate_MachineLockNote(PartType t) {
    if (terrainTool.creative) return "";
    if (!ResearchGate_On()) return "";
    const ResearchState& team = ResearchGate_Team();
    int n = 0;
    const ResearchNode* first = nullptr;
    for (const Factory::RecipeInfo& r : Factory::RecipeList()) {
        if (r.machine != t || r.out.empty() || ResearchGate_RecipeAllowed(team, r.out[0].first)) continue;
        ++n;
        if (!first) first = ResearchGate_NodeForRecipe(r.out[0].first);
    }
    if (!n) return "";
    return std::to_string(n) + (n == 1 ? " recipe" : " recipes") + " locked: research " + (first ? first->name + " (tier " + std::to_string(first->tier) + ")" : std::string("it"));
}
const ResearchState& ResearchGate_Team() { return Research_Team(selectedTeam ? selectedTeam : ResearchTab_Team()); }

bool ResearchGate_TomeBlocksPart(PartType t) {
    if (!Magic_Enabled() || terrainTool.creative) return false;
    Part p{};
    p.type = t;
    return !Tome_MachineAllowed(Tome_Team(selectedTeam ? selectedTeam : ResearchTab_Team()), PartItem(p));
}

bool ResearchGate_TomeBlocksRecipe(const std::string& output) {
    if (!Magic_Enabled() || terrainTool.creative) return false;
    return !Tome_RecipeAllowed(Tome_Team(selectedTeam ? selectedTeam : ResearchTab_Team()), output);
}

bool ResearchGate_LoadMilestonesText(const std::string& text, std::string& error) {
    std::map<int, TierMilestone> out;
    std::set<int> gateTiers;
    std::istringstream in(text);
    int lineNo = 0, tier = -1;
    for (std::string raw; std::getline(in, raw);) {
        ++lineNo;
        const std::string line = Trim(raw);
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> cols;
        { std::istringstream cs(line); for (std::string c; std::getline(cs, c, '|');) cols.push_back(Trim(c)); }
        if (cols[0] == "milestone") {
            if (tier < 0 || cols.size() < 2) { error = "tiers.txt line " + std::to_string(lineNo) + ": a milestone line outside a tier"; return false; }
            MilestoneLine ml;
            ml.text = cols.size() > 2 ? cols[2] : "";
            ml.track = cols.size() > 3 ? cols[3] : "TEC"; // (#3770) optional 4th column: the track
            if (ml.track != "TEC" && ml.track != "MAG" && ml.track != "EXP" && ml.track != "CIV") {
                error = "tiers.txt line " + std::to_string(lineNo) + ": milestone '" + cols[1] + "': no such track (TEC, MAG, EXP, CIV)";
                return false;
            }
            if (cols.size() > 4) { // (#3770) the reserved latch flag column: "latch" (default) or "persistent"
                if (cols[4] != "latch" && cols[4] != "persistent") { error = "tiers.txt line " + std::to_string(lineNo) + ": milestone '" + cols[1] + "': the latch flag is latch or persistent"; return false; }
                ml.persistent = cols[4] == "persistent";
            }
            // Options separated by " or "; the first names the kind, later ones may leave it out ("throughput lv_pack 9 10").
            std::string spec = cols[1], kind;
            size_t at = 0;
            while (at <= spec.size()) {
                const size_t orAt = spec.find(" or ", at);
                std::istringstream os(spec.substr(at, orAt == std::string::npos ? std::string::npos : orAt - at));
                std::vector<std::string> w;
                for (std::string x; os >> x;) w.push_back(x);
                if (!w.empty() && (w[0] == "deliver" || w[0] == "build" || w[0] == "find" || w[0] == "core" || w[0] == "settlers-housed" || w[0] == "room-role" || w[0] == "settlers-fed" || w[0] == "needs-met" || w[0] == "settlers-working" || w[0] == "caravan-trades" || w[0] == "mill-fed" || w[0] == "harvest" || w[0] == "depth" || w[0] == "kill" || w[0] == "rite" || w[0] == "site")) { kind = w[0]; w.erase(w.begin()); } // (#3770)
                if (kind.empty() || (w.empty() && kind != "core")) { error = "tiers.txt line " + std::to_string(lineNo) + ": milestone '" + cols[1] + "': deliver, build, find or core what?"; return false; } // (#3770)
                if (kind == "core" && !w.empty()) { error = "tiers.txt line " + std::to_string(lineNo) + ": milestone '" + cols[1] + "': core takes no argument"; return false; } // (#3770)
                MilestoneOption o;
                o.kind = kind; o.what = w.empty() ? "" : w[0]; // (#3770) core takes no argument
                if (kind == "deliver") o.count = w.size() > 1 ? atoi(w[1].c_str()) : 0;
                // (#3782) the civ kinds: how many of what, and for how many days (the minutes field reused)
                if (kind == "settlers-housed") { o.what = ""; o.count = atoi(w[0].c_str()); }
                else if (kind == "caravan-trades") { o.what = ""; o.count = atoi(w[0].c_str()); }
                else if (kind == "harvest") { o.what = ""; o.count = atoi(w[0].c_str()); }
                else if (kind == "room-role") o.count = w.size() > 1 ? atoi(w[1].c_str()) : 0; // (what stays the role)
                else if (kind == "settlers-fed") { o.what = ""; o.count = atoi(w[0].c_str()); o.minutes = w.size() > 1 ? atoi(w[1].c_str()) : 0; }
                else if (kind == "needs-met") { o.what = ""; o.count = atoi(w[0].c_str()); o.minutes = w.size() > 1 ? atoi(w[1].c_str()) : 0; }
                else if (kind == "mill-fed") { o.what = ""; o.minutes = atoi(w[0].c_str()); }
                else if (kind == "depth") { o.what = ""; o.count = w.size() > 0 ? atoi(w[0].c_str()) : 0; } // (metres)
                else if (kind == "kill") o.count = w.size() > 1 ? atoi(w[1].c_str()) : 0;
                else if (kind == "rite") { if (w.size() != 1) { error = "tiers.txt line " + std::to_string(lineNo) + ": milestone '" + cols[1] + "': rite takes exactly one argument"; return false; } o.what = w[0]; }
                else if (kind == "site") { if (w.size() != 2) { error = "tiers.txt line " + std::to_string(lineNo) + ": milestone '" + cols[1] + "': site takes exactly two arguments"; return false; } o.what = w[0]; o.item = w[1]; }
                // (settlers-working: what stays the machine name)
                if (kind == "build" && o.what == "throughput") {
                    o.item = w.size() > 1 ? w[1] : "";
                    o.count = w.size() > 2 ? atoi(w[2].c_str()) : 0;
                    o.minutes = w.size() > 3 ? atoi(w[3].c_str()) : 0;
                }
                ml.options.push_back(o);
                if (orAt == std::string::npos) break;
                at = orAt + 4;
            }
            TierMilestone& tm = out[tier];
            tm.tier = tier;
            tm.lines.push_back(ml);
        } else if (cols[0] == "gate") { // (#3770) "gate | milestones" under a tier; default "gate | tasks"
            if (tier < 0) { error = "tiers.txt line " + std::to_string(lineNo) + ": a gate line outside a tier"; return false; }
            if (cols.size() != 2) { error = "tiers.txt line " + std::to_string(lineNo) + ": a gate line takes one value: tasks or milestones"; return false; }
            if (cols[1] == "milestones") {
                if (tier == 0) { error = "tiers.txt line " + std::to_string(lineNo) + ": tier 0 ends on tasks"; return false; }
                gateTiers.insert(tier);
            } else if (cols[1] != "tasks") { error = "tiers.txt line " + std::to_string(lineNo) + ": gate: tasks or milestones"; return false; }
        } else if (cols[0] != "task" && cols.size() >= 4) {
            tier = atoi(cols[0].c_str()); // a tier's header line: "3 | Steel | ..."
        }
    }
    milestones = std::move(out);
    milestoneGateTiers = std::move(gateTiers); // (#3770) committed only on success: a failed parse leaves the old table
    if (!gMilestoneSaveFields) gMilestoneSaveFields = [](int tier, int line) -> std::string { // (#3770)
        const TierMilestone* m = ResearchGate_Milestone(tier);
        if (!m || line < 0 || line >= (int)m->lines.size()) return "";
        const MilestoneLine& l = m->lines[line];
        return " T" + std::to_string(tier) + "-" + l.track + "-" + std::to_string(line) + (l.persistent ? " persistent" : " latch");
    };
    return true;
}

void ResearchGate_InstallDisassembly() { // (#1427 L7c) an item's ladder tier for the disassembly yield; foods are never taken apart
    gDisassemblyLadderTier = [](const std::string& item) {
        int t = RecipeBook_UnlockTier(item);
        if (t < 0) if (const ResearchNode* n = ResearchGate_NodeForRecipe(item)) t = n->tier;
        if (t < 0) if (const ResearchNode* n = ResearchGate_NodeForMachineItem(item)) t = n->tier;
        return t;
    };
    gDisassemblyExclude = [](const std::string& item) { return Survival_IsFood(item); };
}

void ResearchGate_InstallTierGate() { // (#1271 L6b-2) tiers 3-7 close on their research milestone as well as their tasks; (#3770) a milestones tier closes on its count alone
    gQuestTierGate = [](int tier) {
        if (!ResearchGate_On()) return true;
        if (ResearchGate_TierGatesOnMilestones(tier)) return !ResearchGate_Milestone(tier) || ResearchGate_MilestoneMet(ResearchGate_Team(), tier); // (#3770) the switch: N of the tier's lines; a switched tier with no table stays on tasks
        return tier < kFirstMilestoneTier || tier > kLastMilestoneTier || (tier > kRequiredMilestoneTier && !ResearchGate_Milestone(tier)) || ResearchGate_MilestoneMet(ResearchGate_Team(), tier);
    };
    gQuestTierOnMilestones = [](int tier) { return ResearchGate_On() && ResearchGate_TierGatesOnMilestones(tier) && ResearchGate_Milestone(tier); }; // (#3770) a milestones tier's tasks do not gate; with no lines it stays on tasks (#5682)
}

bool ResearchGate_LoadMilestones(const char* path) {
    std::ifstream f(path);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!ResearchGate_LoadMilestonesText(ss.str(), error)) { printf("research: %s\n", error.c_str()); return false; }
    const std::string problems = ResearchGate_ValidateMilestones();
    if (!problems.empty()) printf("research: %s", problems.c_str());
    return true;
}

const TierMilestone* ResearchGate_Milestone(int tier) {
    auto it = milestones.find(tier);
    return it == milestones.end() ? nullptr : &it->second;
}
bool ResearchGate_TierGatesOnMilestones(int tier) { return milestoneGateTiers.count(tier) > 0; } // (#3770)
// (#3770) N milestone lines open a milestones tier: 2 in phase I (T1-T3), 3 in phase II (T4-T6), 4 in phases III-V (T7+).
int ResearchGate_MilestoneNeed(int tier) { return tier <= 3 ? 2 : tier <= 6 ? 3 : 4; }

std::string ResearchGate_ValidateMilestones() {
    std::string out;
    for (const auto& [tier, m] : milestones)
        if ((tier < kFirstMilestoneTier || tier > kLastMilestoneTier) && !ResearchGate_TierGatesOnMilestones(tier) && !(tier < kFirstMilestoneTier && std::all_of(m.lines.begin(), m.lines.end(), [](const MilestoneLine& l) { return l.track == "CIV"; }))) out += "tier " + std::to_string(tier) + ": a milestone (tiers 3-8 always; other tiers only with 'gate | milestones')\n"; // (#3782) a tier below the first with only CIV lines takes its milestone without the switch
    for (int tier = kFirstMilestoneTier; tier <= kRequiredMilestoneTier; ++tier) if (!ResearchGate_Milestone(tier)) out += "tier " + std::to_string(tier) + ": no milestone\n"; // (tiers 3-7 are required; tier 8 and switched tiers are optional)
    for (const auto& [tier, m] : milestones) {
        bool deliver = false, build = false, find = false;
        for (const MilestoneLine& l : m.lines)
            for (const MilestoneOption& o : l.options) {
                const std::string where = "tier " + std::to_string(tier) + " milestone '" + o.kind + " " + o.what + "': ";
                if (o.kind == "deliver") { deliver = true; if (o.count <= 0) out += where + "deliver how many?\n"; }
                else if (o.kind == "build") {
                    build = true;
                    if (o.what == "throughput") { if (o.item.empty() || o.count <= 0 || o.minutes <= 0) out += where + "throughput needs <item> <per minute> <minutes>\n"; }
                    else if (o.what != "lab_node" && o.what != "rocket_on_pad") out += where + "no such build (lab_node, throughput, rocket_on_pad)\n";
                } else if (o.kind == "find") { find = true; if (!KnownFind(o.what)) out += where + "no such find\n"; }
                else if (o.kind == "room-role") { // (#3782)
                    if (o.what != "bedroom" && o.what != "workshop" && o.what != "kitchen" && o.what != "library" && o.what != "storage" && o.what != "council") out += where + "no such room role (bedroom, workshop, kitchen, library, storage, council)\n";
                    if (o.count < 1) out += where + "room-role how many?\n";
                } else if (o.kind == "settlers-working") { if (o.what.empty()) out += where + "settlers-working which machine?\n"; } // (#3782)
                else if (o.kind == "settlers-housed") { if (o.count < 1) out += where + "settlers-housed how many?\n"; } // (#3782)
                else if (o.kind == "caravan-trades") { if (o.count < 1) out += where + "caravan-trades how many?\n"; }
                else if (o.kind == "harvest") { if (o.count < 1) out += where + "harvest how many?\n"; }
                else if (o.kind == "settlers-fed") { if (o.count < 1) out += where + "settlers-fed how many settlers?\n"; if (o.minutes < 1) out += where + "settlers-fed how many days?\n"; }
                else if (o.kind == "needs-met") { if (o.count < 1) out += where + "needs-met how many settlers?\n"; if (o.minutes < 1) out += where + "needs-met how many days?\n"; }
                else if (o.kind == "mill-fed") { if (o.minutes < 1) out += where + "mill-fed how many days?\n"; } // (#3782)
                else if (o.kind == "depth") { if (o.count <= 0) out += where + "depth how deep?\n"; }
                else if (o.kind == "kill") { if (o.what.empty() || o.count < 1) out += where + "kill how many of what?\n"; }
                else if (o.kind == "rite") { if (o.what.empty()) out += where + "rite which ritual?\n"; else if (!Ritual_All().empty() && !Ritual_Find(o.what)) out += where + "no such rite\n"; }
                else if (o.kind == "site") { if (o.what != "enter") out += where + "site verb is enter\n"; if (o.item != "mine" && o.item != "ruin") out += where + "no such site kind (mine, ruin)\n"; }
            }
        if (!ResearchGate_TierGatesOnMilestones(tier) && tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier) { // (#3770) a milestones tier takes any mix of lines
            if (!deliver) out += "tier " + std::to_string(tier) + ": the milestone has no delivery\n";
            if (!build) out += "tier " + std::to_string(tier) + ": the milestone has no working build\n";
            if (!find) out += "tier " + std::to_string(tier) + ": the milestone has no find\n";
        }
    }
    return out;
}

bool ResearchGate_CoreDone(const ResearchState& s, int tier) {
    for (const ResearchNode& n : Research_Nodes()) if (n.tier == tier && n.core && !s.Done(n.id)) return false;
    return true;
}

bool ResearchGate_MilestoneMet(const ResearchState& s, int tier) {
    const TierMilestone* m = ResearchGate_Milestone(tier);
    if (!m) return false;
    if (ResearchGate_TierGatesOnMilestones(tier)) { // (#3770) the switch: N of the tier's lines, any mix, team-wide
        const bool core = ResearchGate_CoreDone(s, tier); // a core line counts passively: no marking hook, Done never un-completes
        int met = 0;
        for (int l = 0; l < (int)m->lines.size(); ++l) {
            bool ok = s.milestoneDone.count({ tier, l }) > 0; // latched on the first pass
            for (const MilestoneOption& o : m->lines[l].options) if (o.kind == "core" && core) ok = true;
            if (ok) ++met;
        }
        return met >= ResearchGate_MilestoneNeed(tier);
    }
    if (!ResearchGate_CoreDone(s, tier)) return false; // (a tasks tier: today's rule)
    for (int l = 0; l < (int)m->lines.size(); ++l) // (#3782) CIV lines are not required: a tasks tier does not wait on the civ track
        if (m->lines[l].track != "CIV" && !s.milestoneDone.count({ tier, l })) return false;
    return true;
}

// ---- (#1271 L6b-2) Working on the milestone: hand-ins at a lab, builds, throughput ----
namespace {
ResearchState& TeamMut() { return Research_Team(selectedTeam ? selectedTeam : ResearchTab_Team()); }
void Mark(ResearchState& s, int tier, int line, const std::string& what, std::vector<std::string>* doneLines = nullptr) {
    const TierMilestone* m = ResearchGate_Milestone(tier);
    if (m && line >= 0 && line < (int)m->lines.size() && m->lines[line].persistent) return; // (#3770) a persistent line does not latch on the first pass; phase II decides when it does
    if (!s.milestoneDone.insert({ tier, line }).second) return;
    const std::string text = TextFormat("Tier %d milestone: %s", tier, what.c_str());
    if (doneLines) doneLines->push_back(text); // (#3907) the host sends the completed lines back to the requester
    else GameUI_Toast(text.c_str());
}
}

std::string ResearchGate_LineLabel(const MilestoneLine& l) {
    std::string s;
    for (const MilestoneOption& o : l.options) {
        if (!s.empty()) s += " or ";
        if (o.kind == "core") s += "research the tier's core"; // (#3770)
        else if (o.kind == "deliver") s += "deliver " + std::to_string(std::max(1, (int)std::lround((double)o.count * WorldLengthFactor()))) + " " + o.what; // (#4284) the count this world asks
        else if (o.kind == "build" && o.what == "throughput") s += "make " + std::to_string(o.count) + " " + o.item + " a minute for " + std::to_string(o.minutes) + " minutes";
        else if (o.kind == "settlers-housed") s += "house " + std::to_string(o.count) + " settlers"; // (#3782)
        else if (o.kind == "room-role") s += "have " + std::to_string(o.count) + " " + o.what + " rooms";
        else if (o.kind == "settlers-fed") s += "feed " + std::to_string(o.count) + " settlers for " + std::to_string(o.minutes) + " days";
        else if (o.kind == "needs-met") s += "meet " + std::to_string(o.count) + " settlers' needs for " + std::to_string(o.minutes) + " days";
        else if (o.kind == "settlers-working") s += "a settler runs a " + o.what;
        else if (o.kind == "caravan-trades") s += "carry out " + std::to_string(o.count) + " caravan trades";
        else if (o.kind == "mill-fed") s += "a mill feeds the settlement for " + std::to_string(o.minutes) + " days";
        else if (o.kind == "harvest") s += "bring in " + std::to_string(o.count) + " harvests";
        else if (o.kind == "depth") s += "reach " + std::to_string(o.count) + " m deep and come back";
        else if (o.kind == "kill") s += o.what == "any" ? "fell " + std::to_string(o.count) + " hostiles" : "fell " + std::to_string(o.count) + " " + o.what;
        else if (o.kind == "rite") s += "perform the " + o.what + " ritual";
        else if (o.kind == "site") s += "enter a " + o.item;
        else s += o.kind + " " + o.what;
    }
    return s;
}

int ResearchGate_HandIn() { return ResearchGate_HandIn(inventory); } // (#1271 L6b-2) single player: the local inventory
int ResearchGate_HandIn(Inventory& inv, std::vector<std::string>* doneLines) {
    const int tier = QuestBook_Tier();
    const TierMilestone* m = (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier)) ? ResearchGate_Milestone(tier) : nullptr; // (#3770) a switched tier is marked wherever it is
    if (!m) return 0;
    ResearchState& s = TeamMut();
    int done = 0;
    for (int l = 0; l < (int)m->lines.size(); ++l) {
        if (s.milestoneDone.count({ tier, l })) continue;
        const MilestoneLine& line = m->lines[l];
        for (const MilestoneOption& o : line.options) {
            const int need = std::max(1, (int)std::lround(o.count * (double)WorldLengthFactor())); // (#4284) the preset scales the delivery
            if (o.kind == "deliver" && o.count > 0 && inv.count(o.what) >= need) {
                inv.remove(o.what, need);
                Mark(s, tier, l, line.text.empty() ? ResearchGate_LineLabel(line) : line.text, doneLines); ++done; break;
            }
            if (o.kind == "find") { // its sample, or (the finds step is to come) a ruin's schematic standing in
                const bool suffixed = o.what.size() > 7 && o.what.compare(o.what.size() - 7, 7, "_sample") == 0; // (#5196) crystal_sample is its own item id
                const std::string sample = suffixed ? o.what : o.what + "_sample";
                const char* use = inv.count(sample) > 0 ? sample.c_str() : inv.count("ruin_schematic") > 0 ? "ruin_schematic" : nullptr;
                if (use) { inv.remove(use, 1); Mark(s, tier, l, line.text.empty() ? ResearchGate_LineLabel(line) : line.text, doneLines); ++done; break; }
            }
        }
    }
    return done;
}

void ResearchGate_MarkBuild(const std::string& what) {
    ResearchState& s = TeamMut();
    for (const auto& [tier, m] : milestones) // (#3770) switched tiers mark wherever they are; unswitched keep 3-8
        if (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier))
            for (int l = 0; l < (int)m.lines.size(); ++l)
                for (const MilestoneOption& o : m.lines[l].options)
                    if (o.kind == "build" && o.what == what) Mark(s, tier, l, m.lines[l].text.empty() ? ResearchGate_LineLabel(m.lines[l]) : m.lines[l].text);
}

void ResearchGate_MarkCiv(const std::string& kind, const std::string& what, int count, int days, bool silent) { // (#3782)
    ResearchState& s = TeamMut();
    std::vector<std::string> doneLines; // (#3907) silent: collect instead of toasting
    for (int tier = 1; tier <= kLastMilestoneTier; ++tier) { // (#3782) civ lines mark wherever they are, tier 1 up
        const TierMilestone* m = ResearchGate_Milestone(tier);
        if (!m) continue;
        for (int l = 0; l < (int)m->lines.size(); ++l)
            for (const MilestoneOption& o : m->lines[l].options)
                if (o.kind == kind && o.what == what && o.count <= count && o.minutes <= days) Mark(s, tier, l, m->lines[l].text.empty() ? ResearchGate_LineLabel(m->lines[l]) : m->lines[l].text, silent ? &doneLines : nullptr);
    }
}

void ResearchGate_MarkFind(const std::string& what) {
    ResearchState& s = TeamMut();
    for (const auto& [tier, m] : milestones)
        if (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier))
            for (int l = 0; l < (int)m.lines.size(); ++l)
                for (const MilestoneOption& o : m.lines[l].options)
                    if (o.kind == "find" && o.what == what) Mark(s, tier, l, m.lines[l].text.empty() ? ResearchGate_LineLabel(m.lines[l]) : m.lines[l].text);
}

void ResearchGate_MarkRite(const std::string& id) {
    ResearchState& s = TeamMut();
    for (const auto& [tier, m] : milestones)
        if (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier))
            for (int l = 0; l < (int)m.lines.size(); ++l)
                for (const MilestoneOption& o : m.lines[l].options)
                    if (o.kind == "rite" && o.what == id) Mark(s, tier, l, m.lines[l].text.empty() ? ResearchGate_LineLabel(m.lines[l]) : m.lines[l].text);
}

void ResearchGate_MarkSiteEnter(const std::string& kind) {
    ResearchState& s = TeamMut();
    for (const auto& [tier, m] : milestones)
        if (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier))
            for (int l = 0; l < (int)m.lines.size(); ++l)
                for (const MilestoneOption& o : m.lines[l].options)
                    if (o.kind == "site" && o.what == "enter" && o.item == kind) Mark(s, tier, l, m.lines[l].text.empty() ? ResearchGate_LineLabel(m.lines[l]) : m.lines[l].text);
}

void ResearchGate_MarkDepth(int metres) {
    ResearchState& s = TeamMut();
    for (const auto& [tier, m] : milestones)
        if (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier))
            for (int l = 0; l < (int)m.lines.size(); ++l)
                for (const MilestoneOption& o : m.lines[l].options)
                    if (o.kind == "depth" && o.count <= metres) Mark(s, tier, l, m.lines[l].text.empty() ? ResearchGate_LineLabel(m.lines[l]) : m.lines[l].text);
}

bool ResearchGate_HasDepthLine() {
    for (const auto& [tier, m] : milestones)
        for (const MilestoneLine& l : m.lines)
            for (const MilestoneOption& o : l.options)
                if (o.kind == "depth") return true;
    return false;
}

bool ResearchGate_HasKillLine() {
    for (const auto& [tier, m] : milestones)
        for (const MilestoneLine& l : m.lines)
            for (const MilestoneOption& o : l.options)
                if (o.kind == "kill") return true;
    return false;
}

bool ResearchGate_HasSiteLine() {
    for (const auto& [tier, m] : milestones)
        for (const MilestoneLine& l : m.lines)
            for (const MilestoneOption& o : l.options)
                if (o.kind == "site") return true;
    return false;
}

void ResearchGate_MarkKill(const std::string& species, bool hostile, std::vector<std::string>* doneLines) {
    if (!ResearchGate_HasKillLine()) return;
    ResearchState& s = TeamMut();
    ++s.killCounts[species];
    if (hostile) ++s.killCounts["any"];
    for (const auto& [tier, m] : milestones)
        if (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier))
            for (int l = 0; l < (int)m.lines.size(); ++l)
                for (const MilestoneOption& o : m.lines[l].options)
                    if (o.kind == "kill" && (o.what == species || (o.what == "any" && hostile)) && s.killCounts[o.what] >= o.count)
                        Mark(s, tier, l, m.lines[l].text.empty() ? ResearchGate_LineLabel(m.lines[l]) : m.lines[l].text, doneLines);
}

std::string ResearchGate_KillProgress(const MilestoneLine& l, const ResearchState& s) {
    if (l.options.empty() || l.options[0].kind != "kill") return "";
    const MilestoneOption& o = l.options[0];
    const auto it = s.killCounts.find(o.what);
    const int have = it == s.killCounts.end() ? 0 : it->second;
    return " (" + std::to_string(std::min(have, o.count)) + "/" + std::to_string(o.count) + ")";
}

std::vector<int> ResearchGate_DepthTargets() {
    std::set<int> targets;
    for (const auto& [tier, m] : milestones)
        for (const MilestoneLine& l : m.lines)
            for (const MilestoneOption& o : l.options)
                if (o.kind == "depth") targets.insert(o.count);
    return std::vector<int>(targets.begin(), targets.end());
}

bool ResearchGate_DepthReturn(bool& wasDeep, float depth, float target) {
    if (depth >= target) { wasDeep = true; return false; }
    if (wasDeep && depth < kDepthSurfaceM) { wasDeep = false; return true; }
    return false;
}

int DepthTracker::Step(bool dead, bool flying, int key, bool hasDepth, float depth, float target) {
    if (dead || flying) { Reset(); return -1; }
    if (key != this->key) { Reset(); this->key = key; return -1; } // respawn, teleport or placeAt: a new life
    if (!hasDepth) return -1;
    if (depth >= target) { deep = true; peak = std::max(peak, (int)floorf(depth)); return -1; }
    if (deep && depth < kDepthSurfaceM) { const int p = peak; Reset(); return p; }
    return -1;
}

bool ResearchGate_ThroughputMet(const std::vector<float>& b, int perMinute, int minutes) {
    if (perMinute <= 0 || minutes <= 0 || (int)b.size() < minutes) return false;
    double sum = 0.0;
    for (int i = (int)b.size() - minutes; i < (int)b.size(); ++i) {
        if (b[i] < 0.8f * perMinute) return false; // no minute under 80% (decided)
        sum += b[i];
    }
    return sum / minutes >= perMinute;
}

// Every 10 s: the current tier's throughput lines, from the statistics' per-minute buckets (machine crafts only).
void CheckThroughput() {
    const int tier = QuestBook_Tier();
    const TierMilestone* m = (ResearchGate_TierGatesOnMilestones(tier) || (tier >= kFirstMilestoneTier && tier <= kLastMilestoneTier)) ? ResearchGate_Milestone(tier) : nullptr; // (#3770) a switched tier is marked wherever it is
    if (!m) return;
    ResearchState& s = TeamMut();
    bool any = false;
    for (int l = 0; l < (int)m->lines.size() && !any; ++l)
        if (!s.milestoneDone.count({ tier, l })) for (const MilestoneOption& o : m->lines[l].options) any = any || (o.kind == "build" && o.what == "throughput");
    if (!any) return;
    const FactoryStatsView v = Factory::StatsView(StatWindow::Hour);
    for (int l = 0; l < (int)m->lines.size(); ++l) {
        if (s.milestoneDone.count({ tier, l })) continue;
        for (const MilestoneOption& o : m->lines[l].options) {
            if (o.kind != "build" || o.what != "throughput") continue;
            for (const StatLine& sl : v.items)
                if (sl.item == o.item && v.coveredMinutes >= o.minutes && ResearchGate_ThroughputMet(sl.madeSpark, o.count, o.minutes)) {
                    Mark(s, tier, l, m->lines[l].text.empty() ? ResearchGate_LineLabel(m->lines[l]) : m->lines[l].text);
                    break;
                }
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1271 L1): the gate (off by default), what it gates, and the tier milestones ----
#include <gtest/gtest.h>

namespace {
struct GateOn { bool was; GateOn() : was(ResearchGate_On()) { ResearchGate_SetOn(true); } ~GateOn() { ResearchGate_SetOn(was); } };
}

TEST(ResearchGate, OffItGatesNothing) {
    ASSERT_TRUE(Research_Load());
    const bool was = ResearchGate_On();
    ResearchGate_SetOn(false);
    ResearchState none;
    EXPECT_TRUE(ResearchGate_RecipeAllowed(none, "steel_ingot"));
    EXPECT_TRUE(ResearchGate_PartAllowed(none, PartType::BlastFurnace));
    ResearchGate_SetOn(was);
}

TEST(ResearchGate, OnItGatesWhatANodeUnlocksUntilTheNodeIsDone) {
    ASSERT_TRUE(Research_Load());
    GateOn on;
    ASSERT_NE(ResearchGate_NodeForRecipe("steel_ingot"), nullptr);
    EXPECT_EQ(ResearchGate_NodeForRecipe("steel_ingot")->id, "steelmaking");
    ASSERT_NE(ResearchGate_NodeForPart(PartType::BlastFurnace), nullptr) << "machine:blast_furnace";
    ASSERT_NE(ResearchGate_NodeForPart(PartType::Furnace), nullptr) << "machine:electric_furnace: the furnace part's item";
    ResearchState s;
    EXPECT_FALSE(ResearchGate_RecipeAllowed(s, "steel_ingot"));
    EXPECT_FALSE(ResearchGate_PartAllowed(s, PartType::BlastFurnace));
    EXPECT_FALSE(ResearchGate_RecipeAllowed(s, "blast_furnace")) << "crafting the machine's item: its node too";
    EXPECT_TRUE(ResearchGate_RecipeAllowed(s, "stone_pickaxe")) << "no node names it: not gated here";
    EXPECT_TRUE(ResearchGate_PartAllowed(s, PartType::Kiln));
    s.done.insert("steelmaking");
    EXPECT_TRUE(ResearchGate_RecipeAllowed(s, "steel_ingot"));
    EXPECT_TRUE(ResearchGate_PartAllowed(s, PartType::BlastFurnace));
}

TEST(ResearchGate, TubeRecipeIsGatedByTheFiltersNode) {
    ASSERT_TRUE(Research_Load()) << "resources/data/research.txt (tests run from the repo root)";
    GateOn on;
    ASSERT_NE(ResearchGate_NodeForRecipe("tube"), nullptr) << "filters must name recipe:tube";
    EXPECT_EQ(ResearchGate_NodeForRecipe("tube")->id, "filters");
    ResearchState s; // nothing researched
    EXPECT_FALSE(ResearchGate_RecipeAllowed(s, "tube")) << "node filters gates recipe:tube; the team has not done it";
    s.done.insert("filters");
    EXPECT_TRUE(ResearchGate_RecipeAllowed(s, "tube"));
}

TEST(ResearchGate, SealDraughtIsGatedByTheVacuumTubeNode) {
    ASSERT_TRUE(Research_Load()) << "resources/data/research.txt (tests run from the repo root)";
    GateOn on;
    ASSERT_NE(ResearchGate_NodeForRecipe("potion_vacuum_seal"), nullptr) << "vacuum_tube must name recipe:potion_vacuum_seal";
    EXPECT_EQ(ResearchGate_NodeForRecipe("potion_vacuum_seal")->id, "vacuum_tube");
    ResearchState s; // nothing researched
    EXPECT_FALSE(ResearchGate_RecipeAllowed(s, "potion_vacuum_seal")) << "node vacuum_tube gates recipe:potion_vacuum_seal; the team has not done it";
    s.done.insert("vacuum_tube");
    EXPECT_TRUE(ResearchGate_RecipeAllowed(s, "potion_vacuum_seal"));
}

TEST(ResearchGate, TheSteamTurbineNodeGatesSteelPartsTurbineAndAlternator) { // (#5966)
    ASSERT_TRUE(Research_Load()) << "resources/data/research.txt (tests run from the repo root)";
    GateOn on;
    ResearchState s;
    const char* locked[] = { "steel_shaft", "steel_cogwheel", "steel_large_cogwheel", "steel_gearbox", "steam_turbine", "alternator" };
    for (const char* r : locked) EXPECT_FALSE(ResearchGate_RecipeAllowed(s, r)) << r;
    EXPECT_FALSE(ResearchGate_PartAllowed(s, PartType::SteamTurbine));
    EXPECT_FALSE(ResearchGate_PartAllowed(s, PartType::Alternator));
    EXPECT_TRUE(ResearchGate_PartAllowed(s, PartType::Shaft)) << "wooden shafts stay free";
    s.done.insert("steam_turbine");
    for (const char* r : locked) EXPECT_TRUE(ResearchGate_RecipeAllowed(s, r)) << r;
    EXPECT_TRUE(ResearchGate_PartAllowed(s, PartType::SteamTurbine));
}

TEST(ResearchGate, TheShippedMilestonesLoadAndValidate) {
    ASSERT_TRUE(ResearchGate_LoadMilestones()) << "resources/data/tiers.txt (tests run from the repo root)";
    EXPECT_EQ(ResearchGate_ValidateMilestones(), "");
    EXPECT_EQ(ResearchGate_Milestone(0), nullptr) << "tier 0 ends on tasks";
    for (int t = 1; t <= 2; ++t) { // (#3782) low tiers may hold CIV milestone lines, nothing else
        const TierMilestone* m = ResearchGate_Milestone(t);
        if (!m) continue;
        for (const MilestoneLine& l : m->lines) EXPECT_EQ(l.track, "CIV") << "tier " << t;
    }
    const TierMilestone* t4 = ResearchGate_Milestone(4);
    ASSERT_NE(t4, nullptr);
    bool alternatives = false;
    for (const MilestoneLine& l : t4->lines) if (l.options.size() == 2 && l.options[1].what == "throughput") alternatives = true;
    EXPECT_TRUE(alternatives) << "T4's throughput target: circuits or LV packs";
}

TEST(ResearchGate, ShippedCivRowsParseAndValidate) { // (#3782) phase I CIV rows
    ASSERT_TRUE(ResearchGate_LoadMilestones()) << "resources/data/tiers.txt (tests run from the repo root)";
    EXPECT_EQ(ResearchGate_ValidateMilestones(), "");
    for (int t : {1, 2}) {
        const TierMilestone* m = ResearchGate_Milestone(t);
        ASSERT_NE(m, nullptr) << "tier " << t;
        ASSERT_EQ(m->lines.size(), 3u);
        for (const MilestoneLine& l : m->lines) EXPECT_EQ(l.track, "CIV");
    }
    const TierMilestone* t3 = ResearchGate_Milestone(3);
    ASSERT_NE(t3, nullptr);
    ASSERT_EQ(t3->lines.size(), 9u); // the 5 TEC lines, then the 4 CIV lines
    for (int i = 0; i < 5; ++i) EXPECT_EQ(t3->lines[i].track, "TEC") << "line " << i;
    for (int i = 5; i < 9; ++i) EXPECT_EQ(t3->lines[i].track, "CIV") << "line " << i;
    EXPECT_EQ(t3->lines[5].options[0].kind, "room-role");
    EXPECT_EQ(t3->lines[5].options[0].what, "council");
    EXPECT_EQ(t3->lines[6].options[0].kind, "settlers-working");
    EXPECT_EQ(t3->lines[6].options[0].what, "steam");
    for (int t = 0; t <= 8; ++t) EXPECT_FALSE(ResearchGate_TierGatesOnMilestones(t)) << "no gate line is shipped";
}

TEST(ResearchGate, ShippedTierThreeIsMetWithoutItsCivLines) { // (#3782)
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(ResearchGate_LoadMilestones());
    const TierMilestone* m = ResearchGate_Milestone(3);
    ASSERT_NE(m, nullptr);
    ResearchState s;
    for (const ResearchNode& n : Research_Nodes()) if (n.tier == 3 && n.core) s.done.insert(n.id);
    for (int l = 0; l < (int)m->lines.size(); ++l) if (m->lines[l].track == "TEC") s.milestoneDone.insert({ 3, l });
    ASSERT_LT(s.milestoneDone.size(), m->lines.size()) << "tier 3 ships CIV lines";
    EXPECT_TRUE(ResearchGate_MilestoneMet(s, 3));
    s.milestoneDone.erase({ 3, 0 });
    EXPECT_FALSE(ResearchGate_MilestoneMet(s, 3)) << "a TEC line still owed";
}

TEST(ResearchGate, ParsingAndValidationCatchBadMilestones) {
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "3 | Steam | - | text\n"
        "    task | get coal 1 | a task\n"
        "    milestone | deliver steel_plate 50 | fifty plates\n"
        "    milestone | build throughput lv_pack 9 10 or throughput basic_circuit 15 10 | a line\n"
        "    milestone | find coal_seam | a find\n"
        "4 | LV | - | text\n"
        "    milestone | deliver basic_circuit 0 | none\n"
        "    milestone | build windmill_farm | ?\n"
        "    milestone | find dragon_egg | ?\n"
        "1 | Copper | - | text\n"
        "    milestone | find coal_seam | early\n", error)) << error;
    const TierMilestone* t3 = ResearchGate_Milestone(3);
    ASSERT_NE(t3, nullptr);
    ASSERT_EQ(t3->lines.size(), 3u);
    ASSERT_EQ(t3->lines[1].options.size(), 2u);
    EXPECT_EQ(t3->lines[1].options[1].item, "basic_circuit");
    EXPECT_EQ(t3->lines[1].options[1].count, 15);
    EXPECT_EQ(t3->lines[1].options[1].minutes, 10);
    const std::string v = ResearchGate_ValidateMilestones();
    EXPECT_NE(v.find("deliver how many"), std::string::npos) << v;
    EXPECT_NE(v.find("no such build"), std::string::npos);
    EXPECT_NE(v.find("no such find"), std::string::npos);
    EXPECT_NE(v.find("tier 1: a milestone"), std::string::npos);
    EXPECT_NE(v.find("tier 5: no milestone"), std::string::npos);
    EXPECT_FALSE(ResearchGate_LoadMilestonesText("    milestone | find coal_seam | before any tier\n", error));
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#1276) Luna is tier 8: its milestone is allowed (optional), a tier 9 is not.
TEST(ResearchGate, ATier8MilestoneIsAllowedAndOptionalAndTier9IsNot) {
    std::ifstream f("resources/data/tiers.txt");
    ASSERT_TRUE(f.good()) << "tests run from the repo root";
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string shipped = ss.str();
    const std::string milestone = "    milestone | deliver helium_3 10 | helium\n    milestone | build rocket_on_pad | a pad\n    milestone | find moon_survey | a survey\n";
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(shipped, error)) << error;
    if (!ResearchGate_Milestone(8)) EXPECT_EQ(ResearchGate_ValidateMilestones(), "") << "without a tier 8 milestone the table stays valid";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(shipped + "\n8 | Luna | - | text\n" + milestone, error)) << error;
    EXPECT_NE(ResearchGate_Milestone(8), nullptr);
    EXPECT_EQ(ResearchGate_ValidateMilestones(), "") << "a complete tier 8 milestone validates";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(shipped + "\n9 | Beyond | - | text\n" + milestone, error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("tier 9: a milestone"), std::string::npos);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

TEST(ResearchGate, TheShippedTier8MilestoneLoadsAndValidates) {
    ASSERT_TRUE(ResearchGate_LoadMilestones());
    EXPECT_EQ(ResearchGate_ValidateMilestones(), "");
    const TierMilestone* m = ResearchGate_Milestone(8);
    ASSERT_NE(m, nullptr);
    ASSERT_EQ(m->lines.size(), 3u);
    ASSERT_EQ(m->lines[0].options.size(), 1u);
    EXPECT_EQ(m->lines[0].options[0].kind, "deliver");
    EXPECT_EQ(m->lines[0].options[0].what, "anorthite");
    EXPECT_EQ(m->lines[0].options[0].count, 16);
    EXPECT_EQ(m->lines[1].options[0].kind, "build");
    EXPECT_EQ(m->lines[1].options[0].what, "rocket_on_pad");
    EXPECT_EQ(m->lines[2].options[0].kind, "find");
    EXPECT_EQ(m->lines[2].options[0].what, "luna_sample");
    EXPECT_TRUE(KnownFind("luna_sample"));
}

// (#3770) A switched tier outside the old bounds takes milestone lines, and every tier's lines get the option checks.
TEST(ResearchGate, SwitchedTierOutsideTheOldBoundsTakesAndValidatesMilestoneLines) {
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("9 | Beyond | - | text\n"
                                                "    gate | milestones\n"
                                                "    milestone | deliver helium_3 10 | a deliver\n"
                                                "    milestone | deliver helium_3 5 | a rite | MAG\n", error)) << error;
    EXPECT_NE(ResearchGate_Milestone(9), nullptr);
    EXPECT_EQ(ResearchGate_ValidateMilestones().find("tier 9: a milestone"), std::string::npos);
    // (spec inputs "milestone | deliver | ..." / "milestone | build | ...": the parser (untouched) refuses a kind with
    //  no what, so the empty-what option that reaches the build check rides a valid kind: "build" with an empty what)
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("9 | Beyond | - | text\n"
                                                "    gate | milestones\n"
                                                "    milestone | deliver helium_3 0 | a bad line\n"
                                                "    milestone | deliver helium_3 10 | a deliver\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("deliver how many?"), std::string::npos);
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
                                                "    gate | milestones\n"
                                                "    milestone | build banana | a bad line\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("no such build"), std::string::npos);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

TEST(ResearchGate, AMilestoneNeedsTheCoreResearchAndEveryLine) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(ResearchGate_LoadMilestones());
    const TierMilestone* m = ResearchGate_Milestone(3);
    ASSERT_NE(m, nullptr);
    ResearchState s;
    for (int l = 0; l < (int)m->lines.size(); ++l) s.milestoneDone.insert({ 3, l });
    EXPECT_FALSE(ResearchGate_MilestoneMet(s, 3)) << "every line, but no core research";
    for (const ResearchNode& n : Research_Nodes()) if (n.tier == 3 && n.core) s.done.insert(n.id);
    EXPECT_TRUE(ResearchGate_CoreDone(s, 3));
    EXPECT_TRUE(ResearchGate_MilestoneMet(s, 3));
    s.milestoneDone.erase({ 3, 0 });
    EXPECT_FALSE(ResearchGate_MilestoneMet(s, 3)) << "a delivery still owed";
    // The lines done are kept with the team's research (save lines) and merged when a player joins.
    s.milestoneDone.insert({ 3, 0 });
    ResearchState back;
    ASSERT_TRUE(back.FromText(s.Text()));
    EXPECT_EQ(back.milestoneDone, s.milestoneDone);
    ResearchState team;
    Research_Merge(s, team);
    EXPECT_EQ(team.milestoneDone, s.milestoneDone);
}

// (#1271 L6b-2) A throughput target: a 10-minute mean of at least N a minute, no minute under 80% of N (decided).
TEST(ResearchGate, ThroughputNeedsTheMeanAndNoWeakMinute) {
    std::vector<float> steady(12, 15.0f);
    EXPECT_TRUE(ResearchGate_ThroughputMet(steady, 15, 10));
    EXPECT_FALSE(ResearchGate_ThroughputMet(steady, 16, 10)) << "the mean under the target";
    std::vector<float> dip = steady;
    dip[8] = 11.0f; // under 0.8 x 15 = 12
    EXPECT_FALSE(ResearchGate_ThroughputMet(dip, 15, 10)) << "one weak minute";
    std::vector<float> burst = steady;
    burst[0] = 0.0f; // outside the last 10 minutes: it doesn't count
    EXPECT_TRUE(ResearchGate_ThroughputMet(burst, 15, 10));
    EXPECT_FALSE(ResearchGate_ThroughputMet(std::vector<float>(5, 30.0f), 15, 10)) << "not 10 minutes of data yet";
    MilestoneLine l;
    l.options = { { "build", "throughput", "basic_circuit", 15, 10 }, { "build", "throughput", "lv_pack", 9, 10 } };
    EXPECT_EQ(ResearchGate_LineLabel(l), "make 15 basic_circuit a minute for 10 minutes or make 9 lv_pack a minute for 10 minutes");
}

TEST(ResearchGate, TheShippedTiersEightToTenArePlan13) {
    std::ifstream f("resources/data/tiers.txt");
    ASSERT_TRUE(f.good()) << "tests run from the repo root";
    std::stringstream ss;
    ss << f.rdbuf();
    EXPECT_EQ(QuestBook_TierCount(), 11) << "tiers 0-10 only";
    EXPECT_EQ(std::string(QuestBook_TierName(8)), "Orbit and Luna");
    EXPECT_EQ(std::string(QuestBook_TierName(9)), "The Belt");
    EXPECT_EQ(std::string(QuestBook_TierName(10)), "First wave");
    EXPECT_EQ(std::string(QuestBook_TierName(11)), "") << "no tier >= 11";
    std::vector<std::string> got[3]; // the task specs of tiers 8, 9, 10, in file order
    int tier = -1;
    std::string line;
    std::istringstream lines(ss.str());
    while (std::getline(lines, line)) {
        const size_t bar = line.find('|');
        if (bar == std::string::npos) continue;
        const size_t a = line.find_first_not_of(" \t");
        if (a == std::string::npos || line[a] == '#') continue;
        const size_t h = line.substr(a, bar - a).find_last_not_of(" \t");
        if (h == std::string::npos) continue;
        const std::string first = line.substr(a, h + 1);
        if (first[0] >= '0' && first[0] <= '9') tier = atoi(first.c_str());
        else if (first == "task" && tier >= 8 && tier <= 10) {
            const size_t bar2 = line.find('|', bar + 1);
            const std::string spec = line.substr(bar + 1, (bar2 == std::string::npos ? line.size() : bar2) - bar - 1);
            const size_t b = spec.find_first_not_of(" \t");
            if (b != std::string::npos) got[tier - 8].push_back(spec.substr(b, spec.find_last_not_of(" \t") - b + 1));
        }
    }
    EXPECT_EQ(got[0], (std::vector<std::string>{ "visit ring", "visit moon", "get anorthite 16", "get helium3 2" }));
    EXPECT_EQ(got[1], (std::vector<std::string>{ "get nickel_iron_ore 8", "get platinum_ingot 2", "get iridium_ingot 1", "get superconductor 8" }));
    EXPECT_EQ(got[2], (std::vector<std::string>{ "place fusion_reactor", "place mass_driver", "get launched_capsule 1" }));
}

// (#3770) The optional 4th milestone column names the track; a "gate | milestones" line under a tier switches it off tasks.
TEST(ResearchGate, TrackColumnAndGateLineParse) {
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "1 | Copper | - | text\n"
        "    gate | milestones\n"
        "    milestone | deliver copper_ingot 20 | twenty | MAG\n"
        "    milestone | find coal_seam | a find | EXP\n"
        "2 | Bronze | - | text\n"
        "    gate | tasks\n"
        "    milestone | deliver bronze_plate 10 | ten\n"
        "3 | Steam | - | text\n"
        "    milestone | deliver steel_plate 50 | fifty | TEC\n", error)) << error;
    EXPECT_TRUE(ResearchGate_TierGatesOnMilestones(1));
    EXPECT_FALSE(ResearchGate_TierGatesOnMilestones(2)) << "\"gate | tasks\" is the default";
    EXPECT_FALSE(ResearchGate_TierGatesOnMilestones(3)) << "no gate line at all";
    const TierMilestone* t1 = ResearchGate_Milestone(1);
    ASSERT_NE(t1, nullptr);
    ASSERT_EQ(t1->lines.size(), 2u);
    EXPECT_EQ(t1->lines[0].track, "MAG");
    EXPECT_EQ(t1->lines[1].track, "EXP");
    const TierMilestone* t2 = ResearchGate_Milestone(2);
    ASSERT_NE(t2, nullptr);
    EXPECT_EQ(t2->lines[0].track, "TEC") << "no track column";
    const TierMilestone* t3 = ResearchGate_Milestone(3);
    ASSERT_NE(t3, nullptr);
    EXPECT_EQ(t3->lines[0].track, "TEC");
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

TEST(ResearchGate, BadTrackAndGateValuesAreRefused) {
    std::string error;
    ASSERT_FALSE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    milestone | find coal_seam | f | ROGUE\n", error)) << error;
    EXPECT_NE(error.find("no such track"), std::string::npos) << error;
    ASSERT_FALSE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    gate | banana\n", error)) << error;
    EXPECT_NE(error.find("gate: tasks or milestones"), std::string::npos) << error;
    ASSERT_FALSE(ResearchGate_LoadMilestonesText("    gate | milestones\n", error)) << error;
    EXPECT_NE(error.find("outside a tier"), std::string::npos) << error;
    ASSERT_FALSE(ResearchGate_LoadMilestonesText("0 | Primitive | - | text\n    gate | milestones\n", error)) << error;
    EXPECT_NE(error.find("tier 0 ends on tasks"), std::string::npos) << error;
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3770) A milestones tier takes any mix of lines: no delivery, working build or find is asked for.
TEST(ResearchGate, GateSwitchAllowsMilestonesAtTiers1And2) {
    std::string error;
    const std::string text = "1 | Copper | - | text\n"
                             "    gate | milestones\n"
                             "    milestone | find coal_seam | a find\n"
                             "3 | Steam | - | text\n"
                             "    gate | milestones\n"
                             "    milestone | find coal_seam | a find\n";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(text, error)) << error;
    const std::string v = ResearchGate_ValidateMilestones();
    EXPECT_EQ(v.find("tier 1: a milestone"), std::string::npos) << v;
    EXPECT_EQ(v.find("tier 3: the milestone has no delivery"), std::string::npos) << v;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    milestone | find coal_seam | a find\n"
                                                "3 | Steam | - | text\n    milestone | find coal_seam | a find\n", error)) << error;
    const std::string tasks = ResearchGate_ValidateMilestones();
    EXPECT_NE(tasks.find("tier 1: a milestone"), std::string::npos) << tasks;
    EXPECT_NE(tasks.find("tier 3: the milestone has no delivery"), std::string::npos) << tasks;
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

TEST(ResearchGate, ShippedTiersStayTasksAndTec) {
    ASSERT_TRUE(ResearchGate_LoadMilestones()) << "resources/data/tiers.txt (tests run from the repo root)";
    EXPECT_EQ(ResearchGate_ValidateMilestones(), "");
    for (int t = 0; t <= 8; ++t) EXPECT_FALSE(ResearchGate_TierGatesOnMilestones(t)) << "the shipped tiers.txt has no gate line";
    for (int t = 0; t <= 8; ++t) {
        const TierMilestone* m = ResearchGate_Milestone(t);
        if (!m) continue;
        for (const MilestoneLine& l : m->lines) EXPECT_TRUE(l.track == "TEC" || (t >= 1 && t <= 3 && l.track == "CIV")) << "tier " << t; // (#3782) phase I CIV rows on tiers 1-3
    }
}

TEST(ResearchGate, CoreKindParsesAndLabels) {
    std::string error;
    // core: no argument, alone or beside the other kinds in one line's alternatives.
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "1 | Copper | - | text\n"
        "    milestone | core or deliver copper_ingot 5 | five or the core\n"
        "    milestone | core | the tier's core research\n", error));
    const TierMilestone* t1 = ResearchGate_Milestone(1);
    ASSERT_NE(t1, nullptr);
    ASSERT_EQ(t1->lines.size(), 2u);
    ASSERT_EQ(t1->lines[0].options.size(), 2u);
    EXPECT_EQ(t1->lines[0].options[0].kind, "core");
    EXPECT_EQ(t1->lines[0].options[0].what, "");
    EXPECT_EQ(t1->lines[0].options[1].kind, "deliver");
    EXPECT_EQ(t1->lines[0].options[1].count, 5);
    EXPECT_EQ(t1->lines[0].options[1].what, "copper_ingot");
    EXPECT_EQ(t1->lines[1].options[0].kind, "core");
    // The label when a line has no text:
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[1]), "research the tier's core");
    // core takes no argument:
    EXPECT_FALSE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    milestone | core steel | x\n", error));
    EXPECT_NE(error.find("core takes no argument"), std::string::npos) << error;
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3770) A milestones-switched tier needs N of its lines, any mix, no core research.
TEST(ResearchGate, AMilestonesSwitchTierCountsNOfItsLines) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "3 | Steam | - | text\n"
        "    gate | milestones\n"
        "    milestone | deliver steel_plate 50 | a | TEC\n"
        "    milestone | deliver iron_plate 50 | b | MAG\n"
        "    milestone | deliver copper_plate 50 | c | EXP\n", error)) << error;
    EXPECT_EQ(ResearchGate_MilestoneNeed(3), 2);
    EXPECT_EQ(ResearchGate_MilestoneNeed(4), 3);
    EXPECT_EQ(ResearchGate_MilestoneNeed(7), 4);
    ResearchState s;
    EXPECT_FALSE(ResearchGate_MilestoneMet(s, 3)) << "0 of 2";
    s.milestoneDone.insert({ 3, 0 });
    EXPECT_FALSE(ResearchGate_MilestoneMet(s, 3)) << "1 of 2";
    s.milestoneDone.insert({ 3, 2 });
    EXPECT_TRUE(ResearchGate_MilestoneMet(s, 3)) << "2 of 3, any track";
    ResearchState back;
    ASSERT_TRUE(back.FromText(s.Text()));
    EXPECT_EQ(back.milestoneDone, s.milestoneDone) << "the latch survives the save lines";
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3770) A line latches on the first pass: marking it twice keeps one entry, and a latched line stays
// done when its check can no longer pass (the team's state is empty). A persistent line does not latch.
TEST(ResearchGate, ALatchStaysDoneAfterItsCheckGoesFalse) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "3 | Steam | - | text\n"
        "    gate | milestones\n"
        "    milestone | deliver steel_plate 50 | a | TEC\n"
        "    milestone | deliver iron_plate 50 | b | TEC | persistent\n"
        "    milestone | deliver copper_plate 50 | c | TEC\n", error)) << error;
    ResearchState s;
    Mark(s, 3, 0, "test");
    Mark(s, 3, 0, "test"); // (twice: still one entry)
    Mark(s, 3, 1, "test"); // (a persistent line: no latch)
    EXPECT_EQ(s.milestoneDone.size(), 1u);
    EXPECT_EQ(s.milestoneDone.count({ 3, 0 }), 1u);
    Mark(s, 3, 2, "test");
    EXPECT_TRUE(ResearchGate_MilestoneMet(s, 3)) << "2 latched of 3: the count is met although no check can pass now";
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3770) The reserved 5th column parses (default "latch") and is never read in step 1.
TEST(ResearchGate, PersistentFlagParsesAndStaysReserved) {
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "3 | Steam | - | text\n"
        "    milestone | deliver steel_plate 50 | a | TEC\n"
        "    milestone | deliver iron_plate 50 | b | TEC | persistent\n"
        "    milestone | deliver copper_plate 50 | c | TEC | latch\n", error)) << error;
    const TierMilestone* m = ResearchGate_Milestone(3);
    ASSERT_NE(m, nullptr);
    ASSERT_EQ(m->lines.size(), 3u);
    EXPECT_FALSE(m->lines[0].persistent) << "no column: the default";
    EXPECT_TRUE(m->lines[1].persistent);
    EXPECT_FALSE(m->lines[2].persistent) << "\"latch\": the default";
    EXPECT_FALSE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | deliver steel_plate 50 | a | TEC | whenever\n", error)) << error;
    EXPECT_NE(error.find("latch or persistent"), std::string::npos) << error;
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3770) A tasks tier keeps today's rule: the core research done and every line done.
TEST(ResearchGate, TasksTierGateBehavesExactlyAsToday) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    const std::string tasks = "3 | Steam | - | text\n"
                              "    milestone | deliver steel_plate 50 | a\n"
                              "    milestone | deliver iron_plate 50 | b\n";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(tasks, error)) << error;
    ResearchState s;
    s.milestoneDone.insert({ 3, 0 });
    s.milestoneDone.insert({ 3, 1 });
    EXPECT_FALSE(ResearchGate_MilestoneMet(s, 3)) << "a tasks tier still needs the core research";
    for (const ResearchNode& n : Research_Nodes()) if (n.tier == 3 && n.core) s.done.insert(n.id);
    EXPECT_TRUE(ResearchGate_MilestoneMet(s, 3)) << "core done and every line";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    gate | milestones\n"
                              "    milestone | deliver steel_plate 50 | a\n"
                              "    milestone | deliver iron_plate 50 | b\n", error)) << error;
    ResearchState s2;
    s2.milestoneDone.insert({ 3, 0 });
    s2.milestoneDone.insert({ 3, 1 });
    EXPECT_TRUE(ResearchGate_MilestoneMet(s2, 3)) << "2 of 2, the core not required";
    EXPECT_FALSE(ResearchGate_MilestoneMet(ResearchState(), 3)) << "0 of 2";
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3770) A milestones tier opens on its count alone.
TEST(ResearchGate, MilestonesTierOpensOnItsCountNotItsTasks) {
    GateOn on;
    const auto prevGate = gQuestTierGate;
    const auto prevNews = gQuestNews;
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "1 | Copper | - | text\n"
        "    gate | milestones\n"
        "    milestone | deliver copper_ingot 20 | a | TEC\n"
        "    milestone | deliver tin_ingot 10 | b | MAG\n"
        "    milestone | deliver bronze_ingot 5 | c | EXP\n", error)) << error;
    ResearchGate_InstallTierGate();
    ResearchGate_SelectTeam(7);
    gQuestNews = [](const std::string&) {};
    QuestBookState book;
    QuestBook_Select(&book);
    QuestBook_SetTier(1);
    Research_Team(7).milestoneDone.insert({ 1, 0 });
    QuestBook_Update();
    EXPECT_EQ(QuestBook_Tier(), 1) << "1 of 2";
    Research_Team(7).milestoneDone.insert({ 1, 2 });
    QuestBook_Update();
    EXPECT_EQ(QuestBook_Tier(), 2) << "2 of 3 latched";
    ResearchGate_LoadMilestones(); // (shipped table back)
    QuestBook_SetTier(1);
    QuestBook_Update();
    EXPECT_EQ(QuestBook_Tier(), 1) << "tasks tiers unchanged";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    gate | milestones\n", error)) << error; // (#5682)
    QuestBook_Update();
    EXPECT_EQ(QuestBook_Tier(), 1) << "a switched tier with no milestone lines stays on its tasks";
    QuestBook_Select(nullptr);
    ResearchGate_SelectTeam(0);
    gQuestTierGate = prevGate;
    gQuestNews = prevNews;
    ResearchGate_LoadMilestones();
}

// (#3770) A tier opened by the any-route count unlocks its tier-gated recipes: the one check both the
// crafting UI and the host's CraftRequest use (RecipeBook_Unlocked). Team 7 latches 2 of 3 tier-2 lines
// (TEC and EXP, not all tracks) with no tier-2 task done, and trip_hammer ("tier 2") opens.
TEST(ResearchGate, AnyRouteTierOpeningUnlocksItsTierGatedRecipe) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    const Recipe* hammer = nullptr;
    for (const Recipe& r : itemDB.recipes()) if (r.output == "trip_hammer") hammer = &r;
    ASSERT_NE(hammer, nullptr) << "recipes.txt has no trip_hammer";
    GateOn on;
    const auto prevGate = gQuestTierGate;
    const auto prevNews = gQuestNews;
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "2 | Bronze | - | text\n"
        "    gate | milestones\n"
        "    milestone | deliver bronze_plate 10 | a | TEC\n"
        "    milestone | deliver iron_plate 10 | b | MAG\n"
        "    milestone | deliver copper_plate 10 | c | EXP\n", error)) << error;
    ResearchGate_InstallTierGate();
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    gQuestNews = [](const std::string&) {};
    QuestBookState book;
    QuestBook_Select(&book);
    QuestBook_SetTier(1);
    for (int k = 0; k < 9; ++k) book.tasksDone.insert({ 1, k }); // (tier 1's nine tasks: so Update reaches tier 2; tier 2's own tasks stay undone)
    EXPECT_FALSE(RecipeBook_Unlocked(*hammer)) << "tier 1: still locked";
    Research_Team(7).milestoneDone.insert({ 2, 0 });
    Research_Team(7).milestoneDone.insert({ 2, 2 });
    QuestBook_Update();
    EXPECT_GE(QuestBook_Tier(), 2) << "2 of 3 lines, any tracks, tasks undone";
    EXPECT_TRUE(RecipeBook_Unlocked(*hammer)) << "the tier-2 recipe opens with the tier";
    ResearchGate_LoadMilestones();
    QuestBook_Select(nullptr);
    ResearchGate_SelectTeam(0);
    Research_Team(7).milestoneDone.clear();
    gQuestTierGate = prevGate;
    gQuestNews = prevNews;
}

TEST(ResearchGate, SwitchedTierOutsideTheOldBoundsMarksItsBuildLine) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    const std::string build = "    milestone | build lab_node | a build\n";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    gate | milestones\n" + build, error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkBuild("lab_node");
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 1, 0 }), 1u) << "switched tier 1 marked";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n" + build, error)) << error; // (no gate line: tasks)
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkBuild("lab_node");
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 1, 0 }), 0u) << "unswitched tier 1 not marked";
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#4312) MarkFind latches find lines like MarkBuild latches build lines.
TEST(ResearchGate, MarkFindLatchesFindLines) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | find moon_survey | a survey\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkFind("sounding_rocket");
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 0u);
    ResearchGate_MarkFind("moon_survey");
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 1u);
    ResearchGate_LoadMilestones();
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkFind("sounding_rocket");
    const TierMilestone* m = ResearchGate_Milestone(7);
    ASSERT_NE(m, nullptr);
    int l = -1;
    for (int i = 0; i < (int)m->lines.size(); ++i)
        for (const MilestoneOption& o : m->lines[i].options)
            if (o.kind == "find" && o.what == "sounding_rocket") l = i;
    ASSERT_GE(l, 0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 7, l }), 1u);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones();
}

// (#3770) HandIn accepts a switched tier outside the old bounds; an unswitched tier 1 is not looked at.
TEST(ResearchGate, SwitchedTierOutsideTheOldBoundsAcceptsHandIn) {
    // (#7029) HandIn consumes from the global inventory: restore it on exit, early ASSERT returns included.
    struct InventoryRestore7029 { Inventory saved; InventoryRestore7029() : saved(inventory) {} ~InventoryRestore7029() { inventory = saved; } } restoreInventory;
    ASSERT_TRUE(Research_Load());
    std::string error;
    const std::string deliver = "    milestone | deliver copper_ingot 20 | a deliver\n";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    gate | milestones\n" + deliver, error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    QuestBookState book;
    QuestBook_Select(&book);
    QuestBook_SetTier(1);
    inventory.clear();
    inventory.add("copper_ingot", 20);
    EXPECT_EQ(ResearchGate_HandIn(), 1) << "switched tier 1 accepted the hand-in";
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 1, 0 }), 1u) << "the line latched";
    EXPECT_EQ(inventory.count("copper_ingot"), 0) << "the 20 left the inventory";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n" + deliver, error)) << error; // (no gate line: tasks)
    Research_Team(7).milestoneDone.clear();
    inventory.clear();
    inventory.add("copper_ingot", 20);
    EXPECT_EQ(ResearchGate_HandIn(), 0) << "unswitched tier 1 not accepted";
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 1, 0 }), 0u);
    EXPECT_EQ(inventory.count("copper_ingot"), 20) << "nothing taken";
    QuestBook_Select(nullptr);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#5196) A find id that already ends in _sample is the item id; other finds take the suffix.
TEST(ResearchGate, FindHandInDoesNotDoubleTheSampleSuffix) {
    // (#7029) HandIn consumes from the global inventory: restore it on exit, early ASSERT returns included.
    struct InventoryRestore7029 { Inventory saved; InventoryRestore7029() : saved(inventory) {} ~InventoryRestore7029() { inventory = saved; } } restoreInventory;
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | find crystal_sample | a crystal\n    milestone | find coal_seam | a seam\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    QuestBookState book;
    QuestBook_Select(&book);
    QuestBook_SetTier(3);
    inventory.clear();
    inventory.add("crystal_sample", 1);
    inventory.add("coal_seam_sample", 1);
    EXPECT_EQ(ResearchGate_HandIn(), 2);
    EXPECT_EQ(inventory.count("crystal_sample"), 0);
    EXPECT_EQ(inventory.count("coal_seam_sample"), 0);
    QuestBook_Select(nullptr);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#5196) Tiers 7 and 8 both ask for 'build rocket_on_pad' and a line latches the first time its check passes (#3770), so one launch marks both.
TEST(ResearchGate, OnePadLaunchLatchesBothRocketLines) {
    ASSERT_TRUE(Research_Load());
    ASSERT_TRUE(ResearchGate_LoadMilestones());
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkBuild("rocket_on_pad");
    for (int tier : { 7, 8 }) {
        const TierMilestone* m = ResearchGate_Milestone(tier);
        ASSERT_NE(m, nullptr) << tier;
        int line = -1;
        for (int i = 0; i < (int)m->lines.size(); ++i)
            for (const MilestoneOption& o : m->lines[i].options)
                if (o.kind == "build" && o.what == "rocket_on_pad") line = i;
        ASSERT_GE(line, 0) << tier;
        EXPECT_EQ(Research_Team(7).milestoneDone.count({ tier, line }), 1u) << tier;
    }
    Research_Team(7).milestoneDone.clear();
    ResearchGate_SelectTeam(0);
}

// (#4284) The world length preset scales a milestone's delivery cost.
TEST(ResearchGate, LengthPresetScalesMilestoneDelivery) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    gate | milestones\n    milestone | deliver copper_ingot 20 | a deliver\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    QuestBookState book;
    QuestBook_Select(&book);
    QuestBook_SetTier(1);
    inventory.clear();
    World_SetLength(WorldLength::Long); // (need 30: the table's 20 scaled by 1.5)
    inventory.add("copper_ingot", 29);
    EXPECT_EQ(ResearchGate_HandIn(), 0) << "one short pays nothing";
    inventory.add("copper_ingot", 1);
    EXPECT_EQ(ResearchGate_HandIn(), 1) << "the last ingot completes it";
    EXPECT_EQ(inventory.count("copper_ingot"), 0) << "all 30 left the inventory";
    Research_Team(7).milestoneDone.clear();
    inventory.clear();
    World_SetLength(WorldLength::Short); // (need 12: the table's 20 scaled by 0.6)
    inventory.add("copper_ingot", 11);
    EXPECT_EQ(ResearchGate_HandIn(), 0) << "one short pays nothing";
    inventory.add("copper_ingot", 1);
    EXPECT_EQ(ResearchGate_HandIn(), 1) << "the last ingot completes it";
    EXPECT_EQ(inventory.count("copper_ingot"), 0) << "all 12 left the inventory";
    QuestBook_Select(nullptr);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
    inventory.clear();
    World_SetLength(WorldLength::Normal);
}

// (#3907) The overload consumes the given inventory, not the local one, and returns the completed lines instead of toasting them.
TEST(ResearchGate, HandInOverloadConsumesTheGivenInventoryNotTheLocalOne) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    const std::string deliver = "    milestone | deliver copper_ingot 20 | a deliver\n";
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    gate | milestones\n" + deliver, error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    QuestBookState book;
    QuestBook_Select(&book);
    QuestBook_SetTier(1);
    Inventory given;
    given.add("copper_ingot", 20);
    inventory.clear();
    inventory.add("copper_ingot", 5); // (the local inventory holds some but not the full delivery: it must not pay)
    std::vector<std::string> lines;
    EXPECT_EQ(ResearchGate_HandIn(given, &lines), 1) << "the given inventory paid the delivery";
    EXPECT_EQ(given.count("copper_ingot"), 0) << "the 20 left the given inventory";
    EXPECT_EQ(inventory.count("copper_ingot"), 5) << "the local inventory is untouched";
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 1, 0 }), 1u) << "the line latched on the selected team";
    ASSERT_EQ(lines.size(), 1u);
    EXPECT_EQ(lines[0], "Tier 1 milestone: a deliver") << "the completed line comes back instead of a toast";
    QuestBook_Select(nullptr);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
    inventory.clear();
}

// (#3782) The civ kinds parse into their counts and windows and label exactly.
TEST(ResearchGate, CivKindsParseAndLabel) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(
        "1 | Copper | - | text\n"
        "    milestone | settlers-housed 3 | x | CIV\n"
        "    milestone | room-role workshop 2 | y | CIV\n"
        "    milestone | settlers-fed 5 4 | z | CIV\n"
        "    milestone | needs-met 6 3 | w | CIV\n"
        "    milestone | settlers-working pumpjack | v | CIV\n"
        "    milestone | caravan-trades 7 | u | CIV\n"
        "    milestone | mill-fed 9 | t | CIV\n"
        "    milestone | harvest 8 | s | CIV\n", error)) << error;
    const TierMilestone* t1 = ResearchGate_Milestone(1);
    ASSERT_NE(t1, nullptr);
    ASSERT_EQ(t1->lines.size(), 8u);
    EXPECT_EQ(t1->lines[0].options[0].what, ""); EXPECT_EQ(t1->lines[0].options[0].count, 3); EXPECT_EQ(t1->lines[0].options[0].minutes, 0);
    EXPECT_EQ(t1->lines[1].options[0].what, "workshop"); EXPECT_EQ(t1->lines[1].options[0].count, 2);
    EXPECT_EQ(t1->lines[2].options[0].what, ""); EXPECT_EQ(t1->lines[2].options[0].count, 5); EXPECT_EQ(t1->lines[2].options[0].minutes, 4);
    EXPECT_EQ(t1->lines[3].options[0].what, ""); EXPECT_EQ(t1->lines[3].options[0].count, 6); EXPECT_EQ(t1->lines[3].options[0].minutes, 3);
    EXPECT_EQ(t1->lines[4].options[0].what, "pumpjack"); EXPECT_EQ(t1->lines[4].options[0].count, 0);
    EXPECT_EQ(t1->lines[5].options[0].what, ""); EXPECT_EQ(t1->lines[5].options[0].count, 7);
    EXPECT_EQ(t1->lines[6].options[0].what, ""); EXPECT_EQ(t1->lines[6].options[0].minutes, 9);
    EXPECT_EQ(t1->lines[7].options[0].what, ""); EXPECT_EQ(t1->lines[7].options[0].count, 8);
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[0]), "house 3 settlers");
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[1]), "have 2 workshop rooms");
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[2]), "feed 5 settlers for 4 days");
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[3]), "meet 6 settlers' needs for 3 days");
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[4]), "a settler runs a pumpjack");
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[5]), "carry out 7 caravan trades");
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[6]), "a mill feeds the settlement for 9 days");
    EXPECT_EQ(ResearchGate_LineLabel(t1->lines[7]), "bring in 8 harvests");
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3782) The civ option checks, and a bare settlers-working line refused at parse.
TEST(ResearchGate, CivValidationCatchesBadArgs) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | room-role pantry 1 | a | CIV\n"
        "    milestone | settlers-housed 0 | b | CIV\n"
        "    milestone | settlers-fed 0 2 | c | CIV\n"
        "    milestone | mill-fed 0 | d | CIV\n", error)) << error;
    const std::string v = ResearchGate_ValidateMilestones();
    EXPECT_NE(v.find("no such room role"), std::string::npos) << v;
    EXPECT_NE(v.find("how many"), std::string::npos) << v;
    EXPECT_NE(v.find("how many settlers"), std::string::npos) << v;
    EXPECT_NE(v.find("how many days"), std::string::npos) << v;
    ASSERT_FALSE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    milestone | settlers-working | bare | CIV\n", error)) << error;
    EXPECT_NE(error.find("what?"), std::string::npos) << error;
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3782) A tier below the first takes its milestone when every line is CIV, without the gate switch.
TEST(ResearchGate, CivLineAllowedOnUnswitchedLowTier) {
    ASSERT_TRUE(Research_Load());
    GateOn gate;
    ResearchGate_SetOn(false);
    std::ifstream f("resources/data/tiers.txt");
    ASSERT_TRUE(f.good()) << "tests run from the repo root";
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string shipped = ss.str(); // (the table keeps its required tiers 3-7)
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(shipped + "1 | Copper | - | text\n"
        "    milestone | settlers-housed 3 | x | CIV\n", error)) << error;
    EXPECT_EQ(ResearchGate_ValidateMilestones(), "");
    ASSERT_TRUE(ResearchGate_LoadMilestonesText(shipped + "1 | Copper | - | text\n"
        "    milestone | deliver copper_ingot 5 | x | TEC\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("tier 1: a milestone"), std::string::npos);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3782) MarkCiv latches civ lines at the count the event reached, once.
TEST(ResearchGate, MarkCivMarksAndLatches) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 3 | x | CIV\n"
        "    milestone | room-role workshop 1 | y | CIV\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkCiv("settlers-housed", "", 2);
    EXPECT_EQ(Research_Team(7).milestoneDone.size(), 0u) << "2 housed of 3";
    ResearchGate_MarkCiv("settlers-housed", "", 3);
    EXPECT_EQ(Research_Team(7).milestoneDone.size(), 1u);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 1, 0 }), 1u);
    ResearchGate_MarkCiv("settlers-housed", "", 3);
    EXPECT_EQ(Research_Team(7).milestoneDone.size(), 1u) << "the latch keeps one entry";
    ResearchGate_MarkCiv("room-role", "workshop", 1);
    EXPECT_EQ(Research_Team(7).milestoneDone.size(), 2u);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 1, 1 }), 1u);
    ResearchGate_MarkCiv("room-role", "kitchen", 1);
    EXPECT_EQ(Research_Team(7).milestoneDone.size(), 2u) << "another role marks nothing";
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (#3907) Silent marks still latch, and the pinned team reads back.
TEST(ResearchGate, MarkCivSilentMarksWithoutToast) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 3 | x | CIV\n", error)) << error;
    ResearchGate_SelectTeam(8);
    EXPECT_EQ(ResearchGate_SelectedTeam(), 8);
    Research_Team(8).milestoneDone.clear();
    settings.showToasts = true;
    const int toastsBefore = GameUI_TestToastCount();
    ResearchGate_MarkCiv("settlers-housed", "", 3, 0, true);
    EXPECT_EQ(Research_Team(8).milestoneDone.count({ 1, 0 }), 1u);
    ResearchGate_MarkCiv("settlers-housed", "", 3, 0, true);
    EXPECT_EQ(Research_Team(8).milestoneDone.size(), 1u) << "silent mark latches once";
    EXPECT_EQ(GameUI_TestToastCount(), toastsBefore) << "silent marks do not toast";
    ResearchGate_SelectTeam(0);
    EXPECT_EQ(ResearchGate_SelectedTeam(), 0);
    ResearchGate_LoadMilestones();
}

// (#4284) The delivery count in the milestone label is the one this world asks for.
TEST(ResearchGate, LengthPresetScalesDeliveryLineLabel) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n    gate | milestones\n    milestone | deliver copper_ingot 20 | a deliver\n", error)) << error;
    const TierMilestone* m = ResearchGate_Milestone(1);
    ASSERT_TRUE(m != nullptr);
    World_SetLength(WorldLength::Long);
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[0]), "deliver 30 copper_ingot");
    World_SetLength(WorldLength::Short);
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[0]), "deliver 12 copper_ingot");
    World_SetLength(WorldLength::Normal);
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[0]), "deliver 20 copper_ingot");
    ResearchGate_LoadMilestones();
}

// (dormant) The depth kind parses, validates and labels.
TEST(ResearchGate, DepthKindParsesValidatesAndLabels) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | depth 100 | Reach 100 m deep and come back | EXP\n", error)) << error;
    const TierMilestone* m = ResearchGate_Milestone(3);
    ASSERT_NE(m, nullptr);
    ASSERT_EQ(m->lines.size(), 1u);
    ASSERT_EQ(m->lines[0].options.size(), 1u);
    EXPECT_EQ(m->lines[0].options[0].kind, "depth");
    EXPECT_EQ(m->lines[0].options[0].count, 100);
    EXPECT_EQ(m->lines[0].options[0].what, "");
    EXPECT_EQ(m->lines[0].track, "EXP");
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[0]), "reach 100 m deep and come back");
    EXPECT_TRUE(ResearchGate_HasDepthLine());
    EXPECT_EQ(ResearchGate_DepthTargets(), std::vector<int>({100}));
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | depth 0 | Reach 0 m deep and come back | EXP\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("depth how deep?"), std::string::npos);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

TEST(ResearchGate, HasSiteLine) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | depth 100 | Deep | EXP\n", error)) << error;
    EXPECT_FALSE(ResearchGate_HasSiteLine());
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | site enter ruin | Enter a ruin | EXP\n", error)) << error;
    EXPECT_TRUE(ResearchGate_HasSiteLine());
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (dormant) The kill kind parses, validates and labels.
TEST(ResearchGate, KillKindParsesValidatesAndLabels) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | kill tunnel_lurker 2 | Fell a tunnel lurker | EXP\n    milestone | kill any 3 | Fell 3 hostiles | EXP\n", error)) << error;
    const TierMilestone* m = ResearchGate_Milestone(3);
    ASSERT_NE(m, nullptr);
    ASSERT_EQ(m->lines.size(), 2u);
    ASSERT_EQ(m->lines[0].options.size(), 1u);
    EXPECT_EQ(m->lines[0].options[0].kind, "kill");
    EXPECT_EQ(m->lines[0].options[0].what, "tunnel_lurker");
    EXPECT_EQ(m->lines[0].options[0].count, 2);
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[0]), "fell 2 tunnel_lurker");
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[1]), "fell 3 hostiles");
    EXPECT_TRUE(ResearchGate_HasKillLine());
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | kill any 0 | Fell 0 hostiles | EXP\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("kill how many of what?"), std::string::npos);
    ResearchGate_LoadMilestones();
}

// (dormant) Kill counts credit the species and, for hostiles, "any".
TEST(ResearchGate, KillCountsSpeciesAndAny) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | kill tunnel_lurker 2 | Fell a tunnel lurker | EXP\n    milestone | kill any 3 | Fell 3 hostiles | EXP\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    Research_Team(7).killCounts.clear();
    ResearchGate_MarkKill("thornback", false);
    ResearchGate_MarkKill("thornback", false);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 0u);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 1 }), 0u);
    EXPECT_EQ(Research_Team(7).killCounts["any"], 0);
    ResearchGate_MarkKill("tunnel_lurker", true);
    ResearchGate_MarkKill("tunnel_lurker", true);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 1u);
    EXPECT_EQ(Research_Team(7).killCounts["any"], 2);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 1 }), 0u);
    ResearchGate_MarkKill("tunnel_lurker", true);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 1 }), 1u);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones();
}

// (dormant) Kill progress caps at the count asked for.
TEST(ResearchGate, KillProgressShowsCount) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | kill tunnel_lurker 2 | Fell a tunnel lurker | EXP\n    milestone | kill any 3 | Fell 3 hostiles | EXP\n    milestone | depth 100 | Reach 100 m deep and come back | EXP\n", error)) << error;
    const TierMilestone* m = ResearchGate_Milestone(3);
    ASSERT_NE(m, nullptr);
    ResearchState s;
    s.killCounts["tunnel_lurker"] = 5;
    EXPECT_EQ(ResearchGate_KillProgress(m->lines[0], s), " (2/2)");
    s.killCounts["tunnel_lurker"] = 1;
    EXPECT_EQ(ResearchGate_KillProgress(m->lines[0], s), " (1/2)");
    ResearchState empty;
    EXPECT_EQ(ResearchGate_KillProgress(m->lines[1], empty), " (0/3)");
    EXPECT_EQ(ResearchGate_KillProgress(m->lines[2], s), "");
    ResearchGate_LoadMilestones();
}

// (dormant) MarkDepth latches only at the depth the line asks for.
TEST(ResearchGate, MarkDepthLatchesOnlyAtDepth) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | depth 100 | Reach 100 m deep and come back | EXP\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkDepth(99);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 0u);
    ResearchGate_MarkDepth(100);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 1u);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

TEST(ResearchGate, RiteSiteParseAndValidate) {
    const bool hadRituals = !Ritual_All().empty(); // restore the ritual table as it was before this test
    ASSERT_TRUE(Tome_Load()); // aspects: Ritual_Load validates essence reagents against them
    ASSERT_TRUE(Ritual_Load());
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | rite purification | Perform the purification ritual | MAG\n    milestone | site enter ruin | Enter a ruin | EXP\n", error)) << error;
    const TierMilestone* m = ResearchGate_Milestone(3);
    ASSERT_NE(m, nullptr);
    ASSERT_EQ(m->lines.size(), 2u);
    EXPECT_EQ(m->lines[0].options[0].kind, "rite");
    EXPECT_EQ(m->lines[0].options[0].what, "purification");
    EXPECT_EQ(m->lines[0].options[0].item, "");
    EXPECT_EQ(m->lines[1].options[0].kind, "site");
    EXPECT_EQ(m->lines[1].options[0].what, "enter");
    EXPECT_EQ(m->lines[1].options[0].item, "ruin");
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[0]), "perform the purification ritual");
    EXPECT_EQ(ResearchGate_LineLabel(m->lines[1]), "enter a ruin");
    EXPECT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | rite no_such_rite | X | MAG\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("no such rite"), std::string::npos);
    EXPECT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | site clear ruin | X | EXP\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("site verb is enter"), std::string::npos);
    EXPECT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | site enter camp | X | EXP\n", error)) << error;
    EXPECT_NE(ResearchGate_ValidateMilestones().find("no such site kind (mine, ruin)"), std::string::npos);
    EXPECT_FALSE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | rite purification extra | X | MAG\n", error));
    EXPECT_NE(error.find("rite takes exactly one argument"), std::string::npos);
    EXPECT_FALSE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | site enter ruin extra | X | EXP\n", error));
    EXPECT_NE(error.find("site takes exactly two arguments"), std::string::npos);
    ResearchGate_LoadMilestones(); // (the shipped table back)
    if (hadRituals) Ritual_Load(); // (the ritual table as it was before this test)
    else { std::string err; Ritual_LoadText("", err); } // (empty again: Ritual.Declarations expects no loader to have run)
}

TEST(ResearchGate, MarkRiteAndSiteEnter) {
    ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("3 | Steam | - | text\n    milestone | rite purification | Perform the purification ritual | MAG\n    milestone | site enter ruin | Enter a ruin | EXP\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    ResearchGate_MarkRite("weather_calling");
    ResearchGate_MarkSiteEnter("mine");
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 0u);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 1 }), 0u);
    ResearchGate_MarkRite("purification");
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 0 }), 1u);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 1 }), 0u);
    ResearchGate_MarkSiteEnter("ruin");
    EXPECT_EQ(Research_Team(7).milestoneDone.count({ 3, 1 }), 1u);
    ResearchGate_SelectTeam(0);
    ResearchGate_LoadMilestones(); // (the shipped table back)
}

// (dormant) The pure depth-return tracker.
TEST(ResearchGate, DepthReturnTracker) {
    bool wasDeep = false;
    EXPECT_FALSE(ResearchGate_DepthReturn(wasDeep, 50.0f, 100.0f));
    EXPECT_FALSE(wasDeep);
    EXPECT_FALSE(ResearchGate_DepthReturn(wasDeep, 100.0f, 100.0f));
    EXPECT_TRUE(wasDeep);
    EXPECT_FALSE(ResearchGate_DepthReturn(wasDeep, 60.0f, 100.0f));
    EXPECT_TRUE(wasDeep);
    EXPECT_TRUE(ResearchGate_DepthReturn(wasDeep, 4.0f, 100.0f));
    EXPECT_FALSE(wasDeep);
    EXPECT_FALSE(ResearchGate_DepthReturn(wasDeep, 4.0f, 100.0f));
}

// (#3770) Dying deep, then respawning at the surface, must not mark the line.
TEST(ResearchGate, DepthTrackerDeathAtDepth) {
    DepthTracker t;
    EXPECT_EQ(t.Step(false, false, 0, true, 50.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 0, true, 120.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(true, false, 0, true, 120.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 1, true, 2.0f, 100.0f), -1);
}
// (#3770) Dying deep, then a surface Step with the same key, must not mark the line: only the dead reset clears it.
TEST(ResearchGate, DepthTrackerDeathSameKey) {
    DepthTracker t;
    EXPECT_EQ(t.Step(false, false, 0, true, 120.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(true, false, 0, true, 120.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 0, true, 2.0f, 100.0f), -1);
}
// (#3770) A key change (teleport/placeAt) deep, then the surface, must not mark the line.
TEST(ResearchGate, DepthTrackerKeyChangeAtDepth) {
    DepthTracker t;
    EXPECT_EQ(t.Step(false, false, 0, true, 50.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 0, true, 130.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 1, true, 2.0f, 100.0f), -1);
}
// (#3770) The same life walking deep and back up returns the peak.
TEST(ResearchGate, DepthTrackerRoundTrip) {
    DepthTracker t;
    EXPECT_EQ(t.Step(false, false, 0, true, 50.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 0, true, 120.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 0, true, 60.0f, 100.0f), -1);
    EXPECT_EQ(t.Step(false, false, 0, true, 2.0f, 100.0f), 120);
    EXPECT_EQ(t.Step(false, false, 0, true, 2.0f, 100.0f), -1);
}
#endif
