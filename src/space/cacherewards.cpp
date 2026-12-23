// (#2072) A cache's team-side rewards on the host: research units into a node, alternate recipes into the team's list.
// The team store sends both to the team's members when they change (hostserver's TeamStoreTick).
#include "caches.h"
#include "research.h"
#include "tome.h"

void Caches_ApplyTeam(int teamId, std::vector<CacheRoll>& rolls) {
    for (CacheRoll& r : rolls) {
        if (r.kind == CacheReward::Alt) Caches_AddTeamAlt(teamId, r.id);
        if (r.kind == CacheReward::Page && Tome_Find(r.id)) Tome_Team(teamId).Grant(r.id); // (#2405) found, not bought: no aspects spent (#2592: the version goes up, the host's tick sends TomePages)
        if (r.kind != CacheReward::Boost || r.units <= 0) continue;
        const ResearchNode* n = Research_Find(r.id);
        r.units = Research_Boost(Research_Team(teamId), r.id, r.units); // (#3666) under the cap every boost shares
        // (#5529) the line states what was applied, not what was rolled
        if (n) r.text = r.units > 0 ? "Research: " + std::to_string(r.units) + " units of " + n->name
                                    : "Research: nothing added to " + n->name + " (boost limit reached)";
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#2072) A boost adds units to the node (#3666: under the shared 25% cap); an alternate recipe joins the team's list.
TEST(Caches, ApplyTeamAddsResearchUnitsAndAlternates) {
    ASSERT_TRUE(Research_Load());
    Research_Reset(); Caches_ResetTeams();
    const ResearchNode* n = nullptr;
    for (const ResearchNode& c : Research_Nodes()) if (c.units >= 8) { n = &c; break; }
    ASSERT_NE(n, nullptr);
    CacheRoll boost; boost.kind = CacheReward::Boost; boost.id = n->id; boost.units = 1;
    CacheRoll alt; alt.kind = CacheReward::Alt; alt.id = "packed_coke";
    std::vector<CacheRoll> first{ boost, alt };
    Caches_ApplyTeam(5, first);
    EXPECT_EQ(Research_Team(5).progress[n->id], 1);
    EXPECT_FALSE(Research_Team(5).Done(n->id));
    EXPECT_TRUE(Caches_TeamHasAlt(5, "packed_coke"));
    boost.units = n->units;
    std::vector<CacheRoll> big{ boost };
    Caches_ApplyTeam(5, big);
    EXPECT_FALSE(Research_Team(5).Done(n->id)) << "boosts never research a node by themselves";
    EXPECT_EQ(Research_Team(5).progress[n->id], n->units / 4);
    EXPECT_EQ(big[0].units, n->units / 4 - 1) << "(#5529) only what the cap left room for";
    EXPECT_EQ(big[0].text, "Research: " + std::to_string(n->units / 4 - 1) + " units of " + n->name);
    std::vector<CacheRoll> full{ boost };
    Caches_ApplyTeam(5, full);
    EXPECT_EQ(full[0].units, 0);
    EXPECT_EQ(full[0].text, "Research: nothing added to " + n->name + " (boost limit reached)");
    Research_Reset(); Caches_ResetTeams();
}

// (#2405) A found page joins the team's tome without spending anything; a page the tome doesn't know is ignored. Every page
// the shipped caches can hold exists in the tome, is not a late burden page, and is one the Arcane line doesn't hand out.
TEST(Caches, ApplyTeamGivesATomePageAndTheShippedPagesExist) {
    ASSERT_TRUE(Tome_Load());
    ASSERT_TRUE(Caches_Load());
    Tome_Reset();
    CacheRoll page; page.kind = CacheReward::Page; page.id = "wider_sight";
    CacheRoll ghost; ghost.kind = CacheReward::Page; ghost.id = "no_such_page";
    std::vector<CacheRoll> found{ page, ghost };
    Caches_ApplyTeam(7, found);
    EXPECT_TRUE(Tome_Team(7).Has("wider_sight"));
    EXPECT_FALSE(Tome_Team(7).Has("no_such_page"));
    EXPECT_FALSE(Tome_Team(8).Has("wider_sight")) << "only the opening team's tome";
    ASSERT_FALSE(Caches_Pages().empty());
    for (const CachePage& p : Caches_Pages()) {
        const TomePage* t = Tome_Find(p.id);
        ASSERT_NE(t, nullptr) << "caches.txt holds a page the tome doesn't have: " << p.id;
        EXPECT_LE(t->minBurden, 0.0f) << p.id << " is a late burden page";
        EXPECT_NE(p.id, "first_sight") << "discovery gives First Sight";
    }
    Tome_Reset();
}
#endif
