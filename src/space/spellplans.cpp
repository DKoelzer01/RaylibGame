#include "spellplans.h"
#include "spellgraph.h"
#include "spelltokens.h"
#include "foci.h"
#include "tome.h"
#include <map>
#include <tuple>

// The plan cache: keyed by (focus type, program text, tome version, creative).
// File-static to avoid global state issues; cleared by SpellPlans_Clear().
static std::map<std::tuple<int, std::string, uint32_t, bool>, std::shared_ptr<const SpellPlan>> gSpellPlanCache;

// Build the token unlock mask: one entry per SpellTokens_All() token.
std::vector<bool> SpellTokens_UnlockedMask(const TomeState& team, bool all)
{
    const auto& tokens = SpellTokens_All();
    std::vector<bool> mask(tokens.size());
    for (size_t i = 0; i < tokens.size(); ++i) {
        mask[i] = SpellTokens_Unlocked(team, tokens[i].id, all);
    }
    return mask;
}

std::shared_ptr<const SpellPlan> SpellPlans_Get(int focusType, const std::string& program, const TomeState& team, bool all,
                                                std::vector<SpellIssue>* issues)
{
    // Clear issues when given.
    if (issues) {
        issues->clear();
    }

    // Out of range of Foci_Types()?
    const auto& foci = Foci_Types();
    if (focusType < 0 || static_cast<size_t>(focusType) >= foci.size()) {
        return nullptr;
    }

    // Empty program?
    if (program.empty()) {
        return nullptr;
    }

    // Cache key: (focusType, program, team.version, all).
    const auto key = std::make_tuple(focusType, program, team.version, all);

    // Hit?
    auto it = gSpellPlanCache.find(key);
    if (it != gSpellPlanCache.end()) {
        // Leave *issues empty.
        return it->second;
    }

    // Miss: parse the graph.
    SpellGraph graph;
    std::string error;
    if (!SpellGraph_Parse(program, graph, &error)) {
        // Parse failed.
        if (issues) {
            issues->push_back({SpellError::BadFormat, -1, -1, false, error});
        }
        return nullptr;
    }

    // Build the mask.
    const std::vector<bool> mask = SpellTokens_UnlockedMask(team, all);

    // Compile.
    const auto& focus = foci[focusType];
    CompileInput in{&graph, &focus, &mask};
    SpellPlan plan;
    std::vector<SpellIssue> compileIssues;
    const bool ok = Spell_Compile(in, plan, compileIssues);

    // Copy issues to *issues.
    if (issues) {
        issues->insert(issues->end(), compileIssues.begin(), compileIssues.end());
    }

    // On failure, don't cache.
    if (!ok) {
        return nullptr;
    }

    // On success: if the map already holds kSpellPlansMax entries, clear it first.
    if (static_cast<int>(gSpellPlanCache.size()) >= kSpellPlansMax) {
        gSpellPlanCache.clear();
    }

    // Store and return.
    gSpellPlanCache[key] = std::make_shared<const SpellPlan>(plan);
    return gSpellPlanCache[key];
}

int SpellPlans_Size()
{
    return static_cast<int>(gSpellPlanCache.size());
}

void SpellPlans_Clear()
{
    gSpellPlanCache.clear();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "mana.h"

TEST(SpellPlans, SharesOnePlanPerKey)
{
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    ASSERT_TRUE(Tome_Load());
    SpellPlans_Clear();

    TomeState team;
    team.pages.insert("spellcraft");
    team.Grant("cold_and_light");

    const auto& foci = Foci_Types();
    const int wandIdx = Foci_Find("wand");
    const int staffIdx = Foci_Find("staff");

    ASSERT_NE(wandIdx, -1);
    ASSERT_NE(staffIdx, -1);

    const std::string kBurn = "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2";
    const std::string kChill = "g1/rt@1_4,to@8_4,ch@15_4/0.0-1,1.0-2";

    std::vector<SpellIssue> issues;

    // Get wand + kBurn twice: same pointer.
    auto p1 = SpellPlans_Get(wandIdx, kBurn, team, false, &issues);
    auto p2 = SpellPlans_Get(wandIdx, kBurn, team, false, &issues);
    ASSERT_TRUE(p1);
    ASSERT_TRUE(p2);
    ASSERT_EQ(p1, p2);

    // Size should be 1.
    ASSERT_EQ(SpellPlans_Size(), 1);

    // Get staff + kBurn: different pointer, size becomes 2.
    auto p3 = SpellPlans_Get(staffIdx, kBurn, team, false, &issues);
    ASSERT_TRUE(p3);
    ASSERT_NE(p3, p1);
    ASSERT_EQ(SpellPlans_Size(), 2);
}

TEST(SpellPlans, TomeVersionIsPartOfTheKey)
{
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    ASSERT_TRUE(Tome_Load());
    SpellPlans_Clear();

    TomeState team;
    team.pages.insert("spellcraft");

    const int wandIdx = Foci_Find("wand");
    ASSERT_NE(wandIdx, -1);

    const std::string kBurn = "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2";
    std::vector<SpellIssue> issues;

    // Version 0.
    auto p1 = SpellPlans_Get(wandIdx, kBurn, team, false, &issues);
    ASSERT_TRUE(p1);
    ASSERT_EQ(SpellPlans_Size(), 1);

    // A new page changes the tome version (set directly: "spellcraft" is already held, so Grant would change nothing).
    team.version = 1;

    // Get again: different pointer, size becomes 2.
    auto p2 = SpellPlans_Get(wandIdx, kBurn, team, false, &issues);
    ASSERT_TRUE(p2);
    ASSERT_NE(p2, p1);
    ASSERT_EQ(SpellPlans_Size(), 2);
}

TEST(SpellPlans, FailuresAreNotCached)
{
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    ASSERT_TRUE(Tome_Load());
    SpellPlans_Clear();

    TomeState team;
    // No pages granted.

    const int wandIdx = Foci_Find("wand");
    ASSERT_NE(wandIdx, -1);

    const std::string kChill = "g1/rt@1_4,to@8_4,ch@15_4/0.0-1,1.0-2";
    const std::string kBurn = "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2";

    std::vector<SpellIssue> issues;

    // Get wand + kChill without the page: nullptr, issues non-empty with at least one warning=false.
    auto p = SpellPlans_Get(wandIdx, kChill, team, false, &issues);
    ASSERT_FALSE(p);
    ASSERT_FALSE(issues.empty());
    bool hasWarningFalse = false;
    for (const auto& iss : issues) {
        if (!iss.warning) {
            hasWarningFalse = true;
            break;
        }
    }
    ASSERT_TRUE(hasWarningFalse);
    ASSERT_EQ(SpellPlans_Size(), 0);

    // After granting the page, it returns non-null.
    team.Grant("cold_and_light");
    auto p2 = SpellPlans_Get(wandIdx, kChill, team, false, &issues);
    ASSERT_TRUE(p2);
    ASSERT_EQ(SpellPlans_Size(), 1);

    // Get with "" and with "garbage" and with focusType -1 and 99 are all nullptr.
    auto pEmpty = SpellPlans_Get(wandIdx, "", team, false, &issues);
    ASSERT_FALSE(pEmpty);
    ASSERT_EQ(SpellPlans_Size(), 1);

    auto pGarbage = SpellPlans_Get(wandIdx, "garbage", team, false, &issues);
    ASSERT_FALSE(pGarbage);
    ASSERT_EQ(SpellPlans_Size(), 1);

    auto pNeg1 = SpellPlans_Get(-1, kBurn, team, false, &issues);
    ASSERT_FALSE(pNeg1);
    ASSERT_EQ(SpellPlans_Size(), 1);

    auto p99 = SpellPlans_Get(99, kBurn, team, false, &issues);
    ASSERT_FALSE(p99);
    ASSERT_EQ(SpellPlans_Size(), 1);
}

TEST(SpellPlans, AllTokensOpensEverything)
{
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    ASSERT_TRUE(Tome_Load());
    SpellPlans_Clear();

    TomeState team;
    // Plain team, no pages.

    const int wandIdx = Foci_Find("wand");
    ASSERT_NE(wandIdx, -1);

    const std::string kChill = "g1/rt@1_4,to@8_4,ch@15_4/0.0-1,1.0-2";

    // Get wand + kChill with all=true: non-null.
    auto p = SpellPlans_Get(wandIdx, kChill, team, true, nullptr);
    ASSERT_TRUE(p);
}

TEST(SpellPlans, CacheIsBounded)
{
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    ASSERT_TRUE(Foci_Load());
    ASSERT_TRUE(Tome_Load());
    SpellPlans_Clear();

    const int wandIdx = Foci_Find("wand");
    ASSERT_NE(wandIdx, -1);

    const std::string kBurn = "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2";

    // Call Get for kSpellPlansMax + 1 different tome versions.
    for (int i = 0; i <= kSpellPlansMax; ++i) {
        TomeState t;
        t.version = static_cast<uint32_t>(i);

        std::vector<SpellIssue> issues;
        auto p = SpellPlans_Get(wandIdx, kBurn, t, false, &issues);
        ASSERT_TRUE(p);

        // Size never exceeds kSpellPlansMax.
        ASSERT_LE(SpellPlans_Size(), kSpellPlansMax);
    }

    // Ends at 1 (only the last key remains).
    ASSERT_EQ(SpellPlans_Size(), 1);
}

#endif
