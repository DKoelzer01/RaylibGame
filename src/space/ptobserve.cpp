#include "ptobserve.h"

#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

namespace {

const int kMaxInventory = 24, kMaxNearby = 8, kMaxMachines = 6;
const int kMaxCanCraft = 12, kMaxNewRecipes = 12, kMaxEvents = 6;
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
