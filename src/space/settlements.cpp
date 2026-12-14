// Settlements (#3777): the settlement registry: shared food stock, settler needs records, leaver list.
#include "settlements.h"
#include "worldtypes.h"
#include <algorithm>

static std::map<uint64_t, Settlement> gSettlements; // body netId -> settlement; main thread only

void Settlements_Register(Scene& world, uint64_t body, uint64_t settlerId) {
    (void)world;
    gSettlements[body].settlers[settlerId]; // default record; re-registering keeps the existing needs
}
void Settlements_AddFood(Scene& world, uint64_t body, int n) {
    (void)world;
    Settlement& s = gSettlements[body];
    s.food += n;
    if (s.food < 0) s.food = 0;
}
int Settlements_Food(uint64_t body) { auto it = gSettlements.find(body); return it == gSettlements.end() ? 0 : it->second.food; }
double Settlements_Mood(uint64_t body, uint64_t settlerId) {
    auto b = gSettlements.find(body);
    if (b == gSettlements.end()) return 0.0;
    auto s = b->second.settlers.find(settlerId);
    return s == b->second.settlers.end() ? 0.0 : s->second.needs.mood;
}
NeedsEnv Settlements_Env(uint64_t body, uint64_t settlerId) {
    NeedsEnv none{};
    auto b = gSettlements.find(body);
    if (b == gSettlements.end()) return none;
    auto s = b->second.settlers.find(settlerId);
    return s == b->second.settlers.end() ? none : s->second.env;
}
std::vector<uint64_t> Settlements_TakeLeavers(uint64_t body) {
    std::vector<uint64_t> out;
    auto it = gSettlements.find(body);
    if (it != gSettlements.end()) out.swap(it->second.leavers);
    return out;
}
void Settlements_Reset() { gSettlements.clear(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(Settlements, RegisterAddFoodAndAccessors) {
    Settlements_Reset();
    Scene& world = UnitTest::FieldOnlyScene();
    Settlements_Register(world, 55, 1001);
    Settlements_Register(world, 55, 1002);
    EXPECT_DOUBLE_EQ(Settlements_Mood(55, 1001), 1.0); // a fresh settler is content
    EXPECT_EQ(Settlements_Food(55), 0);
    Settlements_AddFood(world, 55, 3);
    Settlements_AddFood(world, 55, -10);
    EXPECT_EQ(Settlements_Food(55), 0); // the stock never goes below zero
    Settlements_AddFood(world, 55, 4);
    EXPECT_EQ(Settlements_Food(55), 4);
    EXPECT_TRUE(Settlements_TakeLeavers(55).empty());
    EXPECT_EQ(Settlements_Food(999), 0);               // unknown body
    EXPECT_DOUBLE_EQ(Settlements_Mood(999, 1001), 0.0);
    NeedsEnv none = Settlements_Env(55, 1001);         // never ticked: every flag false
    EXPECT_FALSE(none.bedMet); EXPECT_FALSE(none.mealMet); EXPECT_FALSE(none.safeMet); EXPECT_FALSE(none.restMet);
    Settlements_Reset();
}
#endif
