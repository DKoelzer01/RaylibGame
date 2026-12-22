// Settler goals (#3776 slice 1): the definitions of settlers.h.
#include "settlers.h"
#include "worldtypes.h"
#include <unordered_map>

// True when the part type belongs in one of the three goal lists.
static bool IsGoalPart(PartType t) {
    return t == PartType::Bed
        || t == PartType::Table || t == PartType::Bench
        || t == PartType::Cauldron || t == PartType::Campfire
        || t == PartType::Anvil || t == PartType::Kiln || t == PartType::Bloomery || t == PartType::ForgeHammer;
}

// Which goal list a part type goes into.
static std::vector<Vector3>& GoalList(SettlerGoals& g, PartType t) {
    if (t == PartType::Bed) return g.bed;
    if (t == PartType::Bench || t == PartType::Anvil || t == PartType::Kiln || t == PartType::Bloomery || t == PartType::ForgeHammer) return g.work;
    return g.table; // Table, Cauldron, Campfire (#3775: Table exists, src/engine/plots.h:90)
}

SettlerGoals Settler_Goals(const Plot& plot) {
    SettlerGoals goals;
    // One point per distinct part in plot.parts order. "The part's cell" is its origin cell.
    for (size_t i = 0; i < plot.parts.size(); ++i) {
        const Part& p = plot.parts[i];
        if (p.type == PartType::Count) continue; // removed part
        if (!IsGoalPart(p.type)) continue;
        const Int3 c = p.origin;
        GoalList(goals, p.type).push_back(plot.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }));
    }
    return goals;
}

// Settler_GoalsFor's cache: a body's goals and the cell count they were built from.
static std::unordered_map<const Planetoid*, SettlerGoals> cache;
static std::unordered_map<const Planetoid*, size_t> cacheCellCounts;

void Settler_GoalsReset() {
    cache.clear();
    cacheCellCounts.clear();
}

const SettlerGoals& Settler_GoalsFor(const Planetoid& body) {
    const Plot* plot = body.plots && !body.plots->plots.empty() ? body.plots->plots.front().get() : nullptr;
    const size_t cells = plot ? plot->cells.size() : 0;
    const auto hit = cache.find(&body);
    if (hit != cache.end() && cacheCellCounts[&body] == cells) return hit->second;
    cache[&body] = plot ? Settler_Goals(*plot) : SettlerGoals{};
    cacheCellCounts[&body] = cells;
    return cache[&body];
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(SettlerGoals, OnePointPerBedKitchenAndWorkshopPart) {
    Plot p;
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 }; // identity axes so toBody is defined
    ASSERT_GE(p.place(Part{ PartType::Bed, { 1, 1, 1 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::Bed, { 1, 2, 1 }, 0, 0 }), 0); // one cell above in y: a bed is 1 cell tall
    ASSERT_GE(p.place(Part{ PartType::Cauldron, { 3, 1, 1 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::Anvil, { 5, 1, 1 }, 0, 0 }), 0); // clear of the cauldron (2x2x2 at x=3,4)
    const SettlerGoals g = Settler_Goals(p);
    EXPECT_EQ(g.bed.size(), 2u);
    EXPECT_EQ(g.table.size(), 1u);
    EXPECT_EQ(g.work.size(), 1u);
    EXPECT_FLOAT_EQ(Vector3Distance(g.bed[0], g.bed[1]), kCellSize);
}

TEST(SettlerGoals, TableAndBenchMapToTableAndWork) {
    Plot p;
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    ASSERT_GE(p.place(Part{ PartType::Table, { 8, 1, 1 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::Bench, { 10, 1, 1 }, 0, 0 }), 0); // one cell each (src/engine/plots.cpp:574)
    const SettlerGoals g = Settler_Goals(p);
    EXPECT_EQ(g.table.size(), 1u); // the Table only: the Bench is a work point
    EXPECT_EQ(g.work.size(), 1u);
    EXPECT_EQ(g.bed.size(), 0u);
}

TEST(SettlerGoals, AnEmptyPlotGivesNoGoals) {
    Plot p;
    const SettlerGoals g = Settler_Goals(p);
    EXPECT_TRUE(g.bed.empty());
    EXPECT_TRUE(g.table.empty());
    EXPECT_TRUE(g.work.empty());
}

#endif // RAYLIBGAME_UNIT_TESTS
