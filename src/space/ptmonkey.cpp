#include "ptmonkey.h"
#include "ptparse.h"

namespace {
struct Family {
    int weight;
    std::vector<std::string> lines;
    int maxCount = 0;
};

const std::vector<Family>& Pool() {
    static const std::vector<Family> pool = {
        { 3, { "goto tree", "goto bush", "goto stone", "goto home", "goto water", "goto clay", "goto machine campfire" }, 0 },
        { 3, { "gather tree", "gather bush", "gather stone" }, 5 },
        { 3, { "mine any_stone", "mine clay", "mine coal", "mine iron_ore", "mine copper_ore", "mine dirt", "mine sand" }, 4 },
        { 2, { "craft planks 2", "craft stone_pick_head", "craft stone_pickaxe", "craft crucible_mold", "craft campfire" }, 0 },
        { 2, { "place campfire" }, 0 },
        { 2, { "insert campfire any_log fuel", "insert campfire any_log" }, 0 },
        { 1, { "take campfire" }, 0 },
        { 2, { "use campfire strike" }, 0 },
        { 2, { "equip stone_pickaxe" }, 0 },
        { 2, { "eat bread", "eat cactus", "eat berries" }, 0 },
        { 2, { "wait" }, 300 },
    };
    return pool;
}
}

PtPolicy_Monkey::PtPolicy_Monkey(int s) : seed(s), rng((unsigned)s) {}

bool PtPolicy_Monkey::Next(const PtObs& obs, PtAction& out) {
    const std::vector<Family>& pool = Pool();
    int total = 0;
    for (const Family& family : pool) total += family.weight;
    std::uniform_int_distribution<int> pick(0, total - 1);
    int r = pick(rng);
    const Family* chosen = nullptr;
    for (const Family& family : pool) {
        r -= family.weight;
        if (r < 0) {
            chosen = &family;
            break;
        }
    }
    std::uniform_int_distribution<size_t> linePick(0, chosen->lines.size() - 1);
    std::string line = chosen->lines[linePick(rng)];
    if (chosen->maxCount > 0) line += " " + std::to_string(1 + (int)(rng() % chosen->maxCount));
    if (line == "craft planks 2") {
        std::string resolved = PtPolicy_Resolve(line, obs.inventory);
        line = resolved.empty() ? "gather tree 3" : resolved;
    }
    std::string err;
    if (!PtParse_Action(line, out, err)) {
        out = PtAction{};
        out.verb = "wait";
        out.n = 5;
    }
    ++calls;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
std::string ActionKey(const PtAction& a) {
    return a.verb + "|" + a.a + "|" + a.b + "|" + std::to_string(a.n);
}

std::vector<std::string> Sequence(int seed, const PtObs& obs, int n) {
    PtPolicy_Monkey policy(seed);
    std::vector<std::string> keys;
    PtAction action;
    for (int i = 0; i < n; ++i) {
        EXPECT_TRUE(policy.Next(obs, action));
        keys.push_back(ActionKey(action));
    }
    return keys;
}
}

TEST(PtMonkey, SameSeedSameSequence) {
    PtObs obs;
    obs.inventory = { "birch_log 3", "stone 4" };
    EXPECT_EQ(Sequence(4182, obs, 40), Sequence(4182, obs, 40));
}

TEST(PtMonkey, DifferentSeedDifferentSequence) {
    PtObs obs;
    obs.inventory = { "birch_log 3", "stone 4" };
    EXPECT_NE(Sequence(1, obs, 40), Sequence(2, obs, 40));
}

TEST(PtMonkey, VerbsAndArgs) {
    PtObs obs;
    obs.inventory = { "birch_log 3" };
    const std::vector<std::string> verbs = {
        "goto", "gather", "mine", "craft", "place", "insert",
        "take", "use", "equip", "eat", "wait"
    };
    for (int seed = 1; seed <= 5; ++seed) {
        PtPolicy_Monkey policy(seed);
        PtAction out;
        for (int i = 0; i < 40; ++i) {
            EXPECT_TRUE(policy.Next(obs, out));
            bool known = false;
            for (const std::string& verb : verbs) {
                if (out.verb == verb) {
                    known = true;
                    break;
                }
            }
            EXPECT_TRUE(known) << "seed " << seed << " call " << i << " verb: " << out.verb;
            if (out.verb == "gather" || out.verb == "mine" || out.verb == "craft" ||
                out.verb == "equip" || out.verb == "place" || out.verb == "eat" ||
                out.verb == "take") {
                EXPECT_FALSE(out.a.empty()) << "seed " << seed << " call " << i;
            } else if (out.verb == "insert" || out.verb == "use") {
                EXPECT_FALSE(out.a.empty()) << "seed " << seed << " call " << i;
                EXPECT_FALSE(out.b.empty()) << "seed " << seed << " call " << i;
            }
        }
    }
}
#endif
