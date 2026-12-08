#include "ptpolicy.h"
#include <cctype>
#include <sstream>

const std::vector<std::string>& PtPolicy_Tier0Script() {
    // The scripted tier-0 walkthrough (#3099), in order: gather, craft the stone pickaxe, mine, then the campfire.
    static const std::vector<std::string> script = {
        "goto tree",
        "gather tree 5",
        "goto bush",
        "gather bush 2",
        "goto stone",
        "gather stone 4",
        "craft stone_pick_head",
        "craft planks 2",
        "craft stone_pickaxe",
        "equip stone_pickaxe",
        "mine any_stone 16",
        "mine clay 4",
        "craft crucible_mold",
        "craft campfire",
        "goto home",
        "place campfire",
        "insert campfire crucible_mold",
        "insert campfire any_log fuel",
        "wait 300 campfire",
        "take campfire",
    };
    return script;
}

std::string PtPolicy_Resolve(const std::string& line, const std::vector<std::string>& inventory) {
    // "craft planks" names no species: the log carried decides it. Every other line passes through unchanged.
    if (line != "craft planks" && line.compare(0, 13, "craft planks ") != 0) return line;
    const std::string suffix = line.size() > 12 ? line.substr(12) : std::string(); // " N" or ""
    // N crafts consume N logs: the count is only given in the suffix ("craft planks" means one craft).
    int n = 1;
    if (!suffix.empty()) {
        std::istringstream iss(suffix);
        std::string count;
        if ((iss >> count) && std::isdigit((unsigned char)count[0])) n = std::stoi(count);
    }
    // Prefer the first log with enough stock; else fall back to the fullest one, so "craft planks 2" never burns a
    // lone birch log. The species name is kept from whichever entry wins.
    std::string species, fallback, fallbackSpecies;
    int fallbackK = 0;
    for (const std::string& entry : inventory) {
        std::istringstream iss(entry);
        std::string token, count;
        if (!(iss >> token)) continue;
        if (token.size() < 4 || token.compare(token.size() - 4, 4, "_log") != 0) continue;
        if (!(iss >> count)) continue;
        if (!std::isdigit((unsigned char)count[0])) continue;
        const int k = std::stoi(count);
        if (k < 1) continue;
        const std::string s = token.substr(0, token.size() - 4);
        if (k >= n) return "craft " + s + "_planks" + suffix;
        if (k > fallbackK) { fallback = s; fallbackK = k; } // ties: the first entry stays
    }
    if (fallback.empty()) return ""; // no log carried: nothing to craft
    return "craft " + fallback + "_planks" + suffix;
}

std::string PtPolicy_Tip(const PtObs& obs) {
    // Only tier 0 has a scripted walkthrough; past it the tip table says nothing.
    if (obs.tier != 0) return "";
    // k is the index of the first task still open: the one the player is stuck on.
    int k = -1;
    for (size_t i = 0; i < obs.tasks.size(); ++i) {
        if (!obs.tasks[i].done) { k = (int)i; break; }
    }
    if (k < 0) return ""; // nothing open: nothing to point at
    switch (k) {
        case 0: return "gather tree 5";
        case 1: return "gather bush 2";
        case 2: return "gather stone 4";
        case 3: return "craft stone_pickaxe";
        case 4: return "mine any_stone 16";
        case 5: return "place campfire";
        case 6: return "craft crucible_mold";
        default: return ""; // the table covers the first seven tasks only
    }
}

bool PtPolicy_Scripted::Next(const PtObs& obs, PtAction& out) {
    if (obs.tier >= 1) return false; // the script only walks tier 0
    // A failed action is retried once, then skipped; index > 0 keeps the first line from being retried.
    if (lastFailed && !retried && index > 0) { --index; retried = true; } else retried = false;
    lastFailed = false;
    const std::vector<std::string>& script = PtPolicy_Tier0Script();
    while (index < script.size()) {
        const std::string line = PtPolicy_Resolve(script[index++], obs.inventory);
        if (line.empty()) continue; // nothing to craft: the step is skipped
        std::string err;
        if (PtParse_Action(line, out, err)) return true; // a line that fails to parse is skipped
    }
    return false; // the script is done
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PtPolicy, ScriptParses) {
    for (const std::string& line : PtPolicy_Tier0Script()) {
        PtAction a;
        std::string err;
        EXPECT_TRUE(PtParse_Action(line, a, err)) << "line: " << line << " err: " << err;
    }
}

TEST(PtPolicy, Resolve) {
    const std::vector<std::string> inv{ "fibre 2", "birch_log 3" };
    EXPECT_EQ(PtPolicy_Resolve("craft planks 2", inv), "craft birch_planks 2");
    EXPECT_EQ(PtPolicy_Resolve("craft planks", inv), "craft birch_planks");
    EXPECT_EQ(PtPolicy_Resolve("craft planks", { "birch_log 0" }), "");
    EXPECT_EQ(PtPolicy_Resolve("craft planks 2", { "birch_log 1", "maple_log 5" }), "craft maple_planks 2");
    EXPECT_EQ(PtPolicy_Resolve("craft planks 3", { "birch_log 1", "maple_log 2" }), "craft maple_planks 3");
    EXPECT_EQ(PtPolicy_Resolve("gather tree 5", inv), "gather tree 5");
}

TEST(PtPolicy, Tip) {
    // Seven tasks, the first two done: the tip names the third, "gather stone 4".
    PtObs obs;
    obs.tier = 0;
    obs.tasks = { { "a", true, "" }, { "b", true, "" }, { "gather stone 4", false, "" }, { "d", false, "" },
                 { "e", false, "" }, { "f", false, "" }, { "g", false, "" } };
    EXPECT_EQ(PtPolicy_Tip(obs), "gather stone 4");
    for (PtTask& t : obs.tasks) t.done = true;
    EXPECT_EQ(PtPolicy_Tip(obs), "");
    obs.tier = 1;
    EXPECT_EQ(PtPolicy_Tip(obs), "");
}

TEST(PtPolicy, RetryOnce) {
    PtPolicy_Scripted policy;
    PtObs obs;
    PtAction a;

    EXPECT_TRUE(policy.Next(obs, a));
    EXPECT_EQ(a.verb, "goto"); EXPECT_EQ(a.a, "tree");
    policy.Result({ false, "", "", 0, 0 });
    EXPECT_TRUE(policy.Next(obs, a));
    EXPECT_EQ(a.verb, "goto"); EXPECT_EQ(a.a, "tree");
    policy.Result({ false, "", "", 0, 0 });
    EXPECT_TRUE(policy.Next(obs, a));
    EXPECT_EQ(a.verb, "gather"); EXPECT_EQ(a.a, "tree"); EXPECT_EQ(a.n, 5);
    obs.tier = 1;
    EXPECT_FALSE(policy.Next(obs, a));
}
#endif
