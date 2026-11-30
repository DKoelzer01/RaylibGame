// (#2072) A cache's team-side rewards on the host: research units into a node, alternate recipes into the team's list.
// The team store sends both to the team's members when they change (hostserver's TeamStoreTick).
#include "caches.h"
#include "research.h"
#include "tome.h"

#include <algorithm>

void Caches_ApplyTeam(int teamId, const std::vector<CacheRoll>& rolls) {
    for (const CacheRoll& r : rolls) {
        if (r.kind == CacheReward::Alt) Caches_AddTeamAlt(teamId, r.id);
        if (r.kind == CacheReward::Page && Tome_Find(r.id)) Tome_Team(teamId).Grant(r.id); // (#2405) found, not bought: no aspects spent (#2592: the version goes up, the host's tick sends TomePages)
        if (r.kind != CacheReward::Boost || r.units <= 0) continue;
        const ResearchNode* n = Research_Find(r.id);
        ResearchState& s = Research_Team(teamId);
        if (!n || s.Done(r.id)) continue;
        int& have = s.progress[r.id];
        have += r.units;
        if (have >= n->units) { // finished, as a lab finishes it
            s.done.insert(r.id);
            s.progress.erase(r.id);
            s.queue.erase(std::remove(s.queue.begin(), s.queue.end(), r.id), s.queue.end());
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#2072) A boost adds units to the node (finishing it when they reach its units); an alternate recipe joins the team's list.
TEST(Caches, ApplyTeamAddsResearchUnitsAndAlternates) {
    ASSERT_TRUE(Research_Load());
    Research_Reset(); Caches_ResetTeams();
    const ResearchNode* n = nullptr;
    for (const ResearchNode& c : Research_Nodes()) if (c.units >= 8) { n = &c; break; }
    ASSERT_NE(n, nullptr);
    CacheRoll boost; boost.kind = CacheReward::Boost; boost.id = n->id; boost.units = n->units / 2;
    CacheRoll alt; alt.kind = CacheReward::Alt; alt.id = "packed_coke";
    Caches_ApplyTeam(5, { boost, alt });
    EXPECT_EQ(Research_Team(5).progress[n->id], n->units / 2);
    EXPECT_FALSE(Research_Team(5).Done(n->id));
    EXPECT_TRUE(Caches_TeamHasAlt(5, "packed_coke"));
    boost.units = n->units;
    Caches_ApplyTeam(5, { boost });
    EXPECT_TRUE(Research_Team(5).Done(n->id)) << "enough units finish the node";
    EXPECT_EQ(Research_Team(5).progress.count(n->id), 0u);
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
    Caches_ApplyTeam(7, { page, ghost });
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
