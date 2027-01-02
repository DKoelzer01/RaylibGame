#include "ptobserve.h"

#include "player.h"
#include "inventory.h"
#include "recipebook.h"
#include "assemblywin.h"
#include "survival.h"
#include "terraintool.h"
#include "toolwear.h"
#include "trees.h"
#include "worldtypes.h"
#include "world.h"
#include <algorithm>
#include <cstddef>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

const int kMaxInventory = 24, kMaxNearby = 8, kMaxMachines = 6;
// 40: the tier-0 list is ~20 items; a smaller cap hid stone_pick_head and the model missed it.
const int kMaxCanCraft = 40, kMaxNewRecipes = 12, kMaxEvents = 6;
const size_t kMaxTextLength = 2800;

std::string Join(const std::vector<std::string>& entries, size_t count) {
    std::string result;
    for (size_t i = 0; i < count; ++i) {
        if (i != 0) result += ", ";
        result += entries[i];
    }
    return result;
}

std::string JoinCapped(const std::vector<std::string>& entries, int maxEntries) {
    if (entries.empty()) return "";
    size_t shown = entries.size();
    if (static_cast<int>(shown) > maxEntries) shown = static_cast<size_t>(maxEntries);
    std::string result = Join(entries, shown);
    if (shown < entries.size()) {
        result += ", +" + std::to_string(entries.size() - shown) + " more";
    }
    return result;
}

std::string FormatTime(int hour, int minute) {
    char buffer[16];
    std::snprintf(buffer, sizeof(buffer), "%02d:%02d", hour, minute);
    return buffer;
}

std::string FormatGameMinutes(double minutes) {
    char buffer[32];
    std::snprintf(buffer, sizeof(buffer), "%.1f min", minutes);
    return buffer;
}

std::string FormatTierMinutes(double minutes) {
    char buffer[48];
    std::snprintf(buffer, sizeof(buffer), "(%.1f min in this tier)", minutes);
    return buffer;
}

} // namespace

std::string PtObs_Text(const PtObs& o) {
    std::string text;
    text += "TURN " + std::to_string(o.turn) + "  day " + std::to_string(o.day) + "  " +
        FormatTime(o.hour, o.minute) + "  game " + FormatGameMinutes(o.gameMinutes) +
        "  tier " + std::to_string(o.tier) + " \"" + o.tierName + "\" " + FormatTierMinutes(o.tierMinutes);
    text += "\nYOU  at " + o.pos + ", " + (o.onGround ? "on ground" : "airborne") +
        ", health " + std::to_string(o.health) + ", food " + std::to_string(o.food) +
        ", holding " + (o.held.empty() ? "nothing" : o.held);
    if (o.heldWear >= 0) text += " (wear " + std::to_string(o.heldWear) + "%)";
    if (!o.last.empty()) text += "\nLAST " + o.last;
    int doneCount = 0;
    for (const PtTask& task : o.tasks) if (task.done) ++doneCount;
    text += "\nTASKS tier " + std::to_string(o.tier) + " (" + std::to_string(doneCount) + "/" +
        std::to_string(o.tasks.size()) + " done)";
    for (const PtTask& task : o.tasks) {
        text += "\n  " + std::string(task.done ? "[x]" : "[ ]") + " " + task.text;
        if (!task.done && !task.progress.empty()) text += "   " + task.progress;
    }
    if (!o.hint.empty()) text += "\nHINT " + o.hint;
    text += "\nINVENTORY (" + std::to_string(o.invKinds) + " kinds, " + std::to_string(o.cellsUsed) +
        "/" + std::to_string(o.cellsTotal) + " cells) " + JoinCapped(o.inventory, kMaxInventory);
    text += "\nNEARBY " + (o.nearby.empty() ? "nothing" : JoinCapped(o.nearby, kMaxNearby));
    text += "\nMACHINES";
    if (!o.machinesHome.empty()) text += " (" + o.machinesHome + ")";
    text += o.machines.empty() ? " none" : " " + JoinCapped(o.machines, kMaxMachines);
    text += "\nCAN CRAFT NOW " + (o.canCraft.empty() ? "none" : JoinCapped(o.canCraft, kMaxCanCraft));
    if (!o.newRecipes.empty()) text += "   NEW RECIPES " + JoinCapped(o.newRecipes, kMaxNewRecipes);
    if (!o.events.empty()) text += "\nEVENTS " + JoinCapped(o.events, kMaxEvents);

    if (text.size() > kMaxTextLength) {
        const std::string marker = "\nINVENTORY (";
        const size_t lineStart = text.find(marker);
        if (lineStart != std::string::npos) {
            const size_t nextLine = text.find('\n', lineStart + 1);
            const size_t lineEnd = nextLine == std::string::npos ? text.size() : nextLine;
            std::string line = text.substr(lineStart, lineEnd - lineStart);
            const size_t paren = line.find(") ");
            if (paren != std::string::npos) {
                const size_t entriesStart = paren + 2;
                std::vector<std::string> entries;
                size_t pos = entriesStart;
                while (pos < line.size()) {
                    const size_t comma = line.find(", ", pos);
                    if (comma == std::string::npos || comma + 2 >= line.size()) {
                        entries.push_back(line.substr(pos));
                        break;
                    }
                    entries.push_back(line.substr(pos, comma - pos));
                    pos = comma + 2;
                }
                size_t shown = entries.size();
                if (shown > static_cast<size_t>(kMaxInventory)) shown = static_cast<size_t>(kMaxInventory);
                while (shown > 0) {
                    std::string rebuilt = line.substr(0, entriesStart) +
                        Join(entries, shown);
                    if (shown < entries.size()) {
                        rebuilt += ", +" + std::to_string(entries.size() - shown) + " more";
                    }
                    const std::string candidate = text.substr(0, lineStart) + rebuilt +
                        (lineEnd < text.size() ? text.substr(lineEnd) : std::string());
                    if (candidate.size() <= kMaxTextLength) {
                        text = candidate;
                        break;
                    }
                    --shown;
                }
                if (shown == 0) {
                    text = text.substr(0, lineStart) + line.substr(0, entriesStart) +
                        (lineEnd < text.size() ? text.substr(lineEnd) : std::string());
                }
            }
        }
    }
    if (text.size() > kMaxTextLength) text.resize(kMaxTextLength);
    return text;
}

namespace {
// 8-way compass from east/north metres; dominant axis wins (2:1).
const char* PtDirOf(float e, float n) {
    if (std::fabs(e) >= 2.0f * std::fabs(n)) return e >= 0 ? "E" : "W";
    if (std::fabs(n) >= 2.0f * std::fabs(e)) return n >= 0 ? "N" : "S";
    return e >= 0 ? (n >= 0 ? "NE" : "SE") : (n >= 0 ? "NW" : "SW");
}
// DVec3 has no dot/cross/normalize (src/engine/dvec3.h); double maths, planet-scale invariant.
double PtDot(DVec3 a, DVec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
DVec3 PtCross(DVec3 a, DVec3 b) {
    return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x };
}
DVec3 PtNormalize(DVec3 v) { const double l = v.length(); return l > 1e-12 ? v * (1.0 / l) : DVec3{}; }
} // namespace

void PtObs_Collect(Scene& s, const PtWorldRefs& refs, PtObs& out) {
    // Clock: same day pattern as Potion_Day (src/space/potions.cpp:83-88). The body is the one
    // the player collides with (player.nearest); no loop over s.objects.
    Planetoid* body = player.nearest;
    const float spin = body ? std::max({ std::fabs(body->spin.x), std::fabs(body->spin.y), std::fabs(body->spin.z) }) : 0.0f;
    const double dayLength = spin > 1e-6f ? 360.0 / spin : 1200.0;
    const double dayFrac = WorldTime() / dayLength;
    out.day = (int)std::floor(dayFrac);
    const double within = dayFrac - out.day;
    out.hour = (int)std::floor(within * 24.0);
    out.minute = (int)std::floor(within * 1440.0) - out.hour * 60;
    out.turn = refs.turn;
    out.last = refs.last;
    out.gameMinutes = WorldTime() / 60.0;

    // Tier, hint, tasks (src/space/survival.h:189-205).
    out.tier = QuestBook_Tier();
    out.tierName = QuestBook_TierName(out.tier);
    out.tierMinutes = QuestBook_TierSeconds(out.tier) / 60.0;
    out.hint = QuestBook_TierText(out.tier);
    const int nTasks = QuestBook_TaskCount(out.tier);
    for (int i = 0; i < nTasks; i++)
        out.tasks.push_back({ QuestBook_TaskText(out.tier, i), QuestBook_TaskDone(out.tier, i), "" });

    // Vitals and held tool.
    out.onGround = player.grounded;
    out.health = (int)std::lround(survival.health);
    out.food = (int)std::lround(survival.food);
    out.held = terrainTool.heldTool.empty() ? std::string("bare hands") : terrainTool.heldTool;
    out.heldWear = terrainTool.heldTool.empty() ? -1
        : (int)std::lround((1.0f - ToolWear_Left(terrainTool.heldTool)) * 100.0f);

    // Position vs home in east/north metres. refs.home is body-local (as Planetoid::toLocalD
    // returns) and is used as is; body-local +X/+Z are not east/north on a sphere, so build the
    // tangent frame at home, the pattern of src/space/buildtool.cpp:795-799 (near-pole fallback).
    if (!body) {
        out.pos = "unknown";
        out.machinesHome = "unknown";
    } else {
        const DVec3 pl = body->toLocalD(player.position);
        const DVec3 up = PtNormalize(refs.home);
        DVec3 east = PtCross({ 0, 1, 0 }, up);
        if (east.length() < 0.1) east = { 1, 0, 0 };  // home at the pole: world Y is up's own axis
        east = PtNormalize(east);
        const DVec3 north = PtCross(up, east);
        const double e = PtDot(pl - refs.home, east), n = PtDot(pl - refs.home, north);
        const int ei = (int)std::lround(e), ni = (int)std::lround(n);
        out.pos = (ei == 0 && ni == 0) ? std::string("home")
            : "home+(" + std::to_string(ei) + " E, " + std::to_string(ni) + " N) m";
        const double de = -e, dn = -n;  // home as seen from the player (the old sign convention)
        const int homeDist = (int)std::lround(std::hypot(de, dn));
        out.machinesHome = homeDist < 1 ? std::string("home")
            : "home " + std::to_string(homeDist) + " m " + PtDirOf((float)de, (float)dn);
        // Nearby plants within 60 m (src/engine/trees.h:182); PtObs_Text caps the list.
        // Plant::base is body-local (trees.h:107), the same space as refs.home; toLocalOf also
        // returns body-local (world.cpp:409-412), so plantsNear's query point matches p.base.
        if (body->trees) {
            const Vector3 local = body->toLocalOf(player.position, s.renderOrigin);
            std::vector<Plant> plants;
            body->trees->plantsNear(local, 60.0f, plants);
            for (const Plant& p : plants) {
                const DVec3 pb{ p.base };
                const double pe = PtDot(pb - pl, east), pn = PtDot(pb - pl, north); // from the player, as a player sees it
                out.nearby.push_back(std::string(p.tree() ? "tree" : (p.stone() ? "stone" : "bush"))
                    + " " + std::to_string((int)std::lround(std::hypot(pe, pn))) + " m " + PtDirOf((float)pe, (float)pn));
            }
        }
    }

    // Inventory: deterministic order by item id.
    std::vector<std::pair<std::string, int>> kinds;
    for (const auto& kv : inventory.all()) if (kv.second > 0) kinds.push_back({ kv.first, kv.second });
    std::sort(kinds.begin(), kinds.end());
    for (const auto& k : kinds)
        out.inventory.push_back(k.first + " " + std::to_string(k.second));
    out.invKinds = (int)kinds.size();
    out.cellsUsed = 0;
    for (const InvSlot& slot : inventory.grid()) if (!slot.empty()) out.cellsUsed++;
    out.cellsTotal = (int)inventory.grid().size();

    // Machines from the run's table.
    for (const auto& m : refs.machines)
        out.machines.push_back(m.second > 1 ? m.first + " x" + std::to_string(m.second) : m.first);
    // Craftable now: known, not locked, and every input carried. A wildcard input (any_planks) counts
    // whatever the player holds that matches it, summed over the whole inventory.
    for (const Recipe& r : itemDB.recipes()) {
        if (!RecipeBook_Known(r) || !RecipeBook_LockReason(r).empty()) continue;
        bool enough = true;
        for (const auto& in : r.inputs) {
            int have = 0;
            if (IsWildcardItem(in.first)) {
                for (const auto& kv : inventory.all()) if (ItemMatches(in.first, kv.first)) have += kv.second;
            } else {
                have = inventory.count(in.first);
            }
            if (have < in.second) { enough = false; break; }
        }
        if (enough) out.canCraft.push_back(r.output);
    }
    for (const std::string& cls : AssemblyWin_Classes()) // (#5530) the assembly window's shapes
        if (AssemblyWin_Known(cls) && AssemblyWin_CanMake(cls, inventory) && std::find(out.canCraft.begin(), out.canCraft.end(), cls) == out.canCraft.end())
            out.canCraft.push_back(cls);
    std::sort(out.canCraft.begin(), out.canCraft.end());
    out.canCraft.erase(std::unique(out.canCraft.begin(), out.canCraft.end()), out.canCraft.end());
    // out.newRecipes and out.events stay as passed in (a later chunk fills them).
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

PtObs MakeFilled() {
    PtObs o;
    o.turn = 37;
    o.day = 1;
    o.hour = 14;
    o.minute = 20;
    o.gameMinutes = 46.2;
    o.tier = 0;
    o.tierName = "Primitive";
    o.tierMinutes = 31.0;
    o.pos = "home+(12 E, -40 N) m";
    o.onGround = true;
    o.health = 100;
    o.food = 71;
    o.held = "stone_pickaxe";
    o.heldWear = 88;
    o.last = "You chop the oak for 6 logs.";
    o.tasks = {
        {"Gather 8 oak logs", true, ""},
        {"Craft a stone pickaxe", true, ""},
        {"Build a workbench", true, ""},
        {"Light a fire", true, ""},
        {"Chop 8 birch logs", false, "3/8"},
        {"Cook a meal", false, ""},
        {"Build a shelter", false, ""}
    };
    o.hint = "Chop more wood before dark.";
    o.invKinds = 2;
    o.cellsUsed = 7;
    o.cellsTotal = 40;
    o.inventory = {"oak_log 6", "fibre 3"};
    o.nearby = {"oak_tree", "birch_tree"};
    o.machines = {};
    o.canCraft = {"stone_pickaxe"};
    o.newRecipes = {};
    o.events = {"A deer drinks at the pond."};
    o.machinesHome = "";
    return o;
}

std::vector<std::string> SplitLines(const std::string& text) {
    std::vector<std::string> lines;
    size_t start = 0;
    while (start <= text.size()) {
        const size_t end = text.find('\n', start);
        if (end == std::string::npos) {
            lines.push_back(text.substr(start));
            break;
        }
        lines.push_back(text.substr(start, end - start));
        start = end + 1;
    }
    return lines;
}

TEST(PtObsText, Filled) {
    const std::string text = PtObs_Text(MakeFilled());
    const std::vector<std::string> lines = SplitLines(text);
    ASSERT_GE(lines.size(), 9u);
    EXPECT_EQ(lines[0], "TURN 37  day 1  14:20  game 46.2 min  tier 0 \"Primitive\" (31.0 min in this tier)");
    EXPECT_EQ(lines[1], "YOU  at home+(12 E, -40 N) m, on ground, health 100, food 71, holding stone_pickaxe (wear 88%)");
    EXPECT_EQ(lines[2], "LAST You chop the oak for 6 logs.");
    EXPECT_EQ(lines[3], "TASKS tier 0 (4/7 done)");
    EXPECT_EQ(lines[4], "  [x] Gather 8 oak logs");
    EXPECT_EQ(lines[8], "  [ ] Chop 8 birch logs   3/8");
    EXPECT_EQ(lines[14], "MACHINES none");
    const size_t turn = text.find("TURN");
    const size_t you = text.find("YOU");
    const size_t last = text.find("LAST");
    const size_t tasks = text.find("TASKS");
    const size_t inventory = text.find("INVENTORY");
    const size_t nearby = text.find("NEARBY");
    const size_t machines = text.find("MACHINES");
    const size_t craft = text.find("CAN CRAFT NOW");
    const size_t events = text.find("EVENTS");
    EXPECT_LT(turn, you);
    EXPECT_LT(you, last);
    EXPECT_LT(last, tasks);
    EXPECT_LT(tasks, inventory);
    EXPECT_LT(inventory, nearby);
    EXPECT_LT(nearby, machines);
    EXPECT_LT(machines, craft);
    EXPECT_LT(craft, events);
}

TEST(PtObsText, Cap) {
    PtObs o = MakeFilled();
    o.inventory.clear();
    for (int i = 0; i < 200; ++i) o.inventory.push_back("item" + std::to_string(i) + " " + std::to_string(i));
    const std::string text = PtObs_Text(o);
    EXPECT_LE(text.size(), 2800u);
    EXPECT_NE(text.find("+176 more"), std::string::npos);
}

TEST(PtObsText, Hard) {
    PtObs o = MakeFilled();
    o.tasks.clear();
    for (int i = 0; i < 40; ++i) o.tasks.push_back({std::string(100, 'x'), false, ""});
    o.inventory.clear();
    for (int i = 0; i < 200; ++i) o.inventory.push_back("item" + std::to_string(i) + " " + std::to_string(i));
    EXPECT_LE(PtObs_Text(o).size(), 2800u);
}

TEST(PtObsText, Empty) {
    const std::string text = PtObs_Text(PtObs{});
    EXPECT_NE(text.find("TURN 0"), std::string::npos);
}

} // namespace
#endif
