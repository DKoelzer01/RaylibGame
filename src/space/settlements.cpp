// Settlements (#3777): the settlement registry: shared food stock, settler needs records, leaver list.
#include "settlements.h"
#include "settlementrooms.h"
#include "animals.h"
#include "worldtypes.h"
#include <algorithm>
#include <cmath>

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

static constexpr float kSafeRadius = 20.0f; // GUESS (#3777)

static double BodyDayLengthSeconds(const Planetoid& body) {
    const float spin = std::max({ std::fabs(body.spin.x), std::fabs(body.spin.y), std::fabs(body.spin.z) });
    return spin > 1e-6f ? 360.0 / (double)spin : 1200.0;
}

// v0 housed: any plot of the body holds a bedroom-role room with at least one bed.
static bool BodyHasBedroom(const Planetoid& body) {
    if (!body.plots) return false;
    for (const auto& pl : body.plots->plots) {
        if (!pl) continue;
        for (const SettlementRoom& r : Settlement_FindRooms(*pl))
            if (r.role == kRoleBedroom && r.furniture[kRoleBedroom] >= 1) return true;
    }
    return false;
}

// A hostile creature of the same body within kSafeRadius of `at` (body-local metres).
static bool HostileNear(const Planetoid& body, Vector3 at) {
    for (int j = 0; j < Animals_Count(); ++j) {
        if (!Animals_Hostile(j)) continue;
        if (Animals_Body(j) != body.name) continue;
        if (Vector3Distance(at, Animals_Position(j)) < kSafeRadius) return true;
    }
    return false;
}

void Settlements_Tick(Scene& world, double dt) {
    (void)world;
    for (auto& entry : gSettlements) {
        Planetoid* body = Planetoid::findNet(entry.first);
        if (!body) continue;
        Settlement& s = entry.second;
        const double dayLength = BodyDayLengthSeconds(*body);
        const bool bedMet = BodyHasBedroom(*body);
        s.leavers.clear();
        for (auto& rec : s.settlers) {
            NeedsEnv env{};
            env.bedMet = bedMet;
            env.restMet = bedMet; // v0 (#3777): rest equals the bed
            // meal: hunger >= a day and stock > 0 (SettlerNeeds_Tick zeroes the hunger)
            if (rec.second.needs.hunger >= dayLength && s.food > 0) { --s.food; env.mealMet = true; }
            // the settler id is its creature's netId; no creature -> safe
            env.safeMet = true;
            const int si = Animals_FindNet(rec.first);
            if (si >= 0) env.safeMet = !HostileNear(*body, Animals_Position(si));
            rec.second.env = env;
            const bool wasLeaving = rec.second.needs.leaving;
            SettlerNeeds_Tick(rec.second.needs, env, dt, dayLength);
            if (!wasLeaving && rec.second.needs.leaving) s.leavers.push_back(rec.first); // reported once
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "scene.h"

namespace {
void BuildShell(Plot& p, int nx, int ny, int nz) {
    for (int z = 0; z < nz; ++z)
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x)
                if (x == 0 || y == 0 || z == 0 || x == nx - 1 || y == ny - 1 || z == nz - 1) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
}
// A 2x2 doorway with an open gate in the x = 0 wall.
void AddGateDoor(Plot& p) {
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) p.remove(p.partAt({ 0, y, z }));
    p.place(Part{ PartType::Gate, { 0, 2, 2 }, 0, 0 });
}
struct BodyRig {
    Scene& world;
    Planetoid* body;
    explicit BodyRig(const char* name, uint64_t netId) : world(UnitTest::FieldOnlyScene()) {
        world.objects.clear();
        body = new Planetoid(name, DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
        body->netId = netId;
        body->plots = std::make_unique<PlotSet>();
        body->plots->createAt(7u, { 0.0f, 0.0f, 0.0f });
        world.objects.push_back(std::unique_ptr<Object>(body));
    }
    ~BodyRig() { Settlements_Reset(); world.objects.clear(); }
    Plot& plot() { return *body->plots->plots.front(); }
};
}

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

TEST(Settlements, HousedFromBedroomRooms) {
    BodyRig rig("housed", 550001);
    Settlements_Register(rig.world, 550001, 1001);
    Settlements_Tick(rig.world, 1.0);
    EXPECT_FALSE(Settlements_Env(550001, 1001).bedMet); // the bare plot holds no room
    BuildShell(rig.plot(), 7, 7, 7); // inside 5 x 5 x 5
    AddGateDoor(rig.plot());
    ASSERT_GE(rig.plot().place(Part{ PartType::Bed, { 1, 1, 1 }, 0, 0 }), 0);
    Settlements_Tick(rig.world, 1.0);
    const NeedsEnv env = Settlements_Env(550001, 1001);
    EXPECT_TRUE(env.bedMet);
    EXPECT_TRUE(env.restMet); // v0: rest equals the bed
}

TEST(Settlements, EatDecrementsStockAndResetsHunger) {
    BodyRig rig("eat", 550002);
    Settlements_Register(rig.world, 550002, 1001);
    Settlements_AddFood(rig.world, 550002, 2);
    Settlements_Tick(rig.world, 1200.0); // not yet a day at tick start
    EXPECT_EQ(Settlements_Food(550002), 2);
    Settlements_Tick(rig.world, 1200.0); // hunger >= a day, stock 2: eats
    EXPECT_EQ(Settlements_Food(550002), 1);
    Settlements_Tick(rig.world, 1.0);    // no second meal at once
    EXPECT_EQ(Settlements_Food(550002), 1);
    EXPECT_FALSE(Settlements_Env(550002, 1001).mealMet);
    Settlements_AddFood(rig.world, 550002, -1); // stock empty
    EXPECT_EQ(Settlements_Food(550002), 0);
    for (int i = 0; i < 1201; ++i) Settlements_Tick(rig.world, 1.0); // hunger passes a day, no stock
    EXPECT_FALSE(Settlements_Env(550002, 1001).mealMet);
    EXPECT_EQ(Settlements_Food(550002), 0);
}
#endif
