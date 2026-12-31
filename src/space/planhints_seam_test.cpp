#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "planhints.h"
#include "structplan.h"
namespace {
SiteBrief MakeBrief() {
    SiteBrief b;
    b.kind = "ruin"; b.culture = "luna"; b.era = "A"; b.purpose = "store";
    b.builder = "guild"; b.age = "old"; b.biome = "steppe"; b.building = "hut"; b.size = "small";
    b.roof = "flat"; b.windows = "none"; b.decor = "plain";
    b.partBudget = 160; b.storeys = 1; b.wear = 0.0f;
    b.facts = { { "@owner", "nobody" } };
    return b;
}
PlanHints FullHints() {
    PlanHints h;
    h.purpose = "mill"; h.size = "large"; h.era = "B"; h.building = "mill";
    h.roof = "pitched"; h.windows = "many"; h.decor = "ivy";
    h.storeys = 3; h.wear10 = 5; h.budget = 100;
    h.facts = { { "pit", "dig here" } };
    return h;
}
}
TEST(PlanHintsSeam, EmptyIsNoop) {
    SiteBrief b = MakeBrief(); const SiteBrief copy = b;
    Plan_ApplyHintsToBrief(b, PlanHints{});
    EXPECT_EQ(b.kind, copy.kind); EXPECT_EQ(b.culture, copy.culture); EXPECT_EQ(b.builder, copy.builder);
    EXPECT_EQ(b.biome, copy.biome); EXPECT_EQ(b.age, copy.age); EXPECT_EQ(b.purpose, copy.purpose);
    EXPECT_EQ(b.size, copy.size); EXPECT_EQ(b.era, copy.era); EXPECT_EQ(b.building, copy.building);
    EXPECT_EQ(b.roof, copy.roof); EXPECT_EQ(b.windows, copy.windows); EXPECT_EQ(b.decor, copy.decor);
    EXPECT_EQ(b.partBudget, copy.partBudget); EXPECT_EQ(b.storeys, copy.storeys);
    EXPECT_FLOAT_EQ(b.wear, copy.wear); EXPECT_EQ(b.facts, copy.facts);
}
TEST(PlanHintsSeam, AppliesFields) {
    SiteBrief b = MakeBrief();
    Plan_ApplyHintsToBrief(b, FullHints());
    EXPECT_EQ(b.purpose, "mill"); EXPECT_EQ(b.size, "large"); EXPECT_EQ(b.era, "B"); EXPECT_EQ(b.building, "mill");
    EXPECT_EQ(b.roof, "pitched"); EXPECT_EQ(b.windows, "many"); EXPECT_EQ(b.decor, "ivy");
    EXPECT_EQ(b.storeys, 3); EXPECT_FLOAT_EQ(b.wear, 0.5f); EXPECT_EQ(b.partBudget, 100);
    ASSERT_EQ(b.facts.size(), 2u);
    EXPECT_EQ(b.facts[1].first, "@pit"); EXPECT_EQ(b.facts[1].second, "dig here");
}
TEST(PlanHintsSeam, BudgetOnlyLowers) {
    SiteBrief b = MakeBrief(); PlanHints h; h.budget = 500;
    Plan_ApplyHintsToBrief(b, h); EXPECT_EQ(b.partBudget, 160);
    h.budget = 40; Plan_ApplyHintsToBrief(b, h); EXPECT_EQ(b.partBudget, 40);
}
TEST(PlanHintsSeam, NeverTouchesIdentity) {
    SiteBrief b = MakeBrief();
    Plan_ApplyHintsToBrief(b, FullHints());
    EXPECT_EQ(b.kind, "ruin"); EXPECT_EQ(b.culture, "luna"); EXPECT_EQ(b.builder, "guild");
    EXPECT_EQ(b.biome, "steppe"); EXPECT_EQ(b.age, "old");
}
#endif
