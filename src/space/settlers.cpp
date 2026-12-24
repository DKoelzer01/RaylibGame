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

// Settler_GoalsFor's cache: a body's goals and the plot (its serial and cell count) they were built from.
static std::unordered_map<const Planetoid*, SettlerGoals> cache;
static std::unordered_map<const Planetoid*, std::pair<uint64_t, size_t>> cacheKeys;
// Settler_BasePlot's cache: the parts are scanned again only when some plot was added, removed or edited.
static std::unordered_map<const Planetoid*, std::pair<uint64_t, const Plot*>> baseCache;

void Settler_GoalsReset() {
    cache.clear();
    cacheKeys.clear();
    baseCache.clear();
}

static int BedCount(const Plot& plot) {
    int n = 0;
    for (const Part& part : plot.parts) n += part.type == PartType::Bed;
    return n;
}

bool Settler_BetterBase(const Plot& a, const Plot& b) {
    const int na = BedCount(a), nb = BedCount(b);
    if (na != nb) return na > nb;
    return a.founded != b.founded ? a.founded < b.founded : a.id < b.id;
}

const Plot* Settler_BasePlot(const Planetoid& body) {
    if (!body.plots) return nullptr;
    uint64_t key = 1469598103934665603ull;
    for (const auto& p : body.plots->plots) // founded and microblocks change without a version bump
        for (const uint64_t v : { p->serial.v << 32 | p->version, (uint64_t)p->founded << 32 | p->microVersion })
            key = (key ^ v) * 1099511628211ull;
    const auto hit = baseCache.find(&body);
    if (hit != baseCache.end() && hit->second.first == key) return hit->second.second;
    const Plot* base = nullptr;
    for (const Plot* p : body.plots->playerPlots())
        if (!base || Settler_BetterBase(*p, *base)) base = p;
    baseCache[&body] = { key, base };
    return base;
}

const SettlerGoals& Settler_GoalsFor(const Planetoid& body) {
    const Plot* plot = Settler_BasePlot(body);
    const std::pair<uint64_t, size_t> key = plot ? std::pair<uint64_t, size_t>{ plot->serial.v, plot->cells.size() } : std::pair<uint64_t, size_t>{};
    const auto hit = cache.find(&body);
    if (hit != cache.end() && cacheKeys[&body] == key) return hit->second;
    cache[&body] = plot ? Settler_Goals(*plot) : SettlerGoals{};
    cacheKeys[&body] = key;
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
