// Settler arrival rules (#3778 part 2): the definitions of settlerarrival.h.
#include "settlerarrival.h"
#include "audio.h"      // Audio_GetListener
#include "gamerng.h"
#include "gameui.h"
#include "net.h"
#include "scene.h"
#include "settlements.h"
#include "settlerbody.h"
#include "settlers.h"
#include "subtitles.h"
#include "voxel.h"      // PlanetField: the dry-land test
#include "world.h"      // WorldTime
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>

static double sPending = 0.0; // dt not yet given to Settlements_Tick

void Arrival_Reset() { sPending = 0.0; }

// A body settlers can arrive at: it has a plot with a bed (Settler_BasePlot) and stays put.
static bool IsBase(const Planetoid& b) { return b.netId != 0 && !b.vehicle && !b.freeFall && Settler_BasePlot(b); }

static Planetoid* FirstBase(Scene& world) {
    for (auto& o : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && IsBase(*p)) return p;
    return nullptr;
}

// Where an arrival stands: a bed of the base plot (IsBase: there is one).
static DVec3 BasePoint(const Planetoid& body) { return DVec3(Settler_GoalsFor(body).bed.front()); }

static void Join(Scene& world, const Planetoid& body, uint64_t netId) {
    Settlements_Register(world, body.netId, netId);
    Settlements_AddFood(world, body.netId, kArrivalRations);
}

bool Arrival_Storyteller(Scene& world, Planetoid& body) {
    if (!Net_IsAuthority() || !IsBase(body)) return false;
    const uint64_t id = Settler_SpawnAt(body.name, BasePoint(body), false);
    if (!id) return false;
    Join(world, body, id);
    GameUI_Toast("A settler has arrived");
    return true;
}

bool Arrival_Recruit(Scene& world, uint64_t netId) {
    if (!Net_IsAuthority()) return false;
    Settler* s = nullptr;
    for (Settler& o : Settlers())
        if (o.netId == netId && o.waiting) { s = &o; break; }
    if (!s) return false;
    Planetoid* base = nullptr; // the survivor's own body when it has one
    for (auto& o : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == s->body && IsBase(*p)) { base = p; break; }
    if (!base) base = FirstBase(world);
    if (!base) return false;
    DVec3 heardAt{}; // where the survivor was asked, in world space
    bool placed = false;
    for (auto& o : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == s->body) { heardAt = p->toWorldD(s->pos.toFloat()); placed = true; break; }
    s->body = base->name;
    s->pos = BasePoint(*base);
    s->waiting = false;
    Join(world, *base, netId);
    // (#4024) the player asked for this: a subtitle, no pop-up. Arrive and leave keep a toast (the player may not see them).
    Subtitles_Event("The survivor joins your settlement", true, placed ? &heardAt : nullptr, Audio_GetListener());
    return true;
}

// The survivor: about kSurvivorDistance from the spawn on dry land, the bearing from the world seed.
static void PlaceSurvivor(Scene& world) {
    if ((int)Settlers().size() >= kSettlerCap || world.objects.empty()) return; // stays due
    auto* body = dynamic_cast<Planetoid*>(world.objects[0].get()); // the start body, as main.cpp's spawn
    const auto* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
    if (!pf) return;
    Settlers_Arrival().survivorPlaced = true; // one try per world: findSpawnDir is too slow to repeat every frame
    const Vector3 up = pf->findSpawnDir(body->seed);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    const float base = (float)((body->seed * 2654435761u) >> 16) / 65536.0f * 2.0f * PI;
    for (const float dist : { kSurvivorDistance, kSurvivorDistance * 0.8f, kSurvivorDistance * 1.2f }) { // fallbacks: GUESS
        for (int k = 0; k < 16; ++k) {
            const float bearing = base + (float)k * (2.0f * PI / 16.0f);
            const Vector3 side = Vector3Add(Vector3Scale(t1, cosf(bearing)), Vector3Scale(t2, sinf(bearing)));
            const Vector3 d = Vector3Normalize(Vector3Add(up, Vector3Scale(side, dist / pf->radius)));
            const float e = pf->elevation(d);
            if (e < 1.0f) continue; // into the sea, the test of events.cpp's Impact
            if (pf->inlandWaterNear(d, 0.0f)) { const float w = pf->waterElevation(d); if (w != PlanetField::kNoWater && w > e - 0.5f) continue; }
            Settler_SpawnAt(body->name, DVec3(Vector3Scale(d, pf->radius + e)), true);
            return;
        }
    }
    printf("arrival: no dry land for a survivor near the spawn on %s\n", body->name.c_str());
}

static double Gap() { return kArrivalMinGapSeconds + (kArrivalMaxGapSeconds - kArrivalMinGapSeconds) * GameRng_Unit(); }

static void RunStoryteller(Scene& world) {
    SettlerArrival& a = Settlers_Arrival();
    Planetoid* base = FirstBase(world);
    if (!base) return; // nowhere to arrive: a due timer stays due
    const double now = WorldTime();
    if (a.nextTime < 0.0) a.nextTime = now + kArrivalFirstSeconds;
    if (now < a.nextTime) return;
    Arrival_Storyteller(world, *base); // at the cap nobody comes, and the next try is a full gap away
    a.nextTime = now + Gap();
}

static void TickSettlements(Scene& world, double dt) {
    Settlements_Tick(world, dt);
    for (auto& o : world.objects) {
        auto* p = dynamic_cast<Planetoid*>(o.get());
        if (!p || !p->netId) continue;
        for (const uint64_t id : Settlements_TakeLeavers(p->netId)) {
            Settlements_Remove(p->netId, id);
            if (Settler_Remove(id)) GameUI_Toast("A settler has left");
        }
    }
}

void Arrival_HostTick(Scene& world, float dt) {
    if (!Net_IsAuthority()) return;
    if (!Settlers_Arrival().survivorPlaced) PlaceSurvivor(world);
    RunStoryteller(world);
    sPending += dt;
    if (sPending < 1.0) return;
    TickSettlements(world, sPending);
    sPending = 0.0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "settlersched.h"
#include "unit_helpers.h"

namespace {
// One body with a plot holding a bed and no spin (a 1200 s day); the survivor already placed.
struct ArrivalRig {
    Scene& world;
    Planetoid* body;
    explicit ArrivalRig(bool plot = true) : world(UnitTest::FieldOnlyScene()) {
        SettlerSched_Reset(); Settlements_Reset(); Arrival_Reset();
        world.objects.clear();
        body = new Planetoid("arrival", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
        body->netId = 550100;
        body->plots = std::make_unique<PlotSet>();
        if (plot) body->plots->createAt(7u, { 0.0f, 100.0f, 0.0f })->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
        world.objects.push_back(std::unique_ptr<Object>(body));
        Settlers_Arrival().survivorPlaced = true;
    }
    ~ArrivalRig() { SettlerSched_Reset(); Settlements_Reset(); Arrival_Reset(); world.objects.clear(); }
};
}

TEST(SettlerArrivalRules, TimerStartsWithABaseAndFiresWhenDue) {
    {
        ArrivalRig bare(false);
        Arrival_HostTick(bare.world, 0.1f);
        EXPECT_LT(Settlers_Arrival().nextTime, 0.0); // no plot: nowhere to arrive
        EXPECT_FALSE(Arrival_Storyteller(bare.world, *bare.body));
    }
    ArrivalRig rig;
    const double now = WorldTime();
    Arrival_HostTick(rig.world, 0.1f);
    EXPECT_DOUBLE_EQ(Settlers_Arrival().nextTime, now + kArrivalFirstSeconds);
    EXPECT_TRUE(Settlers().empty());
    Settlers_Arrival().nextTime = now;
    Arrival_HostTick(rig.world, 0.1f);
    ASSERT_EQ(Settlers().size(), 1u);
    EXPECT_FALSE(Settlers()[0].waiting);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550100, Settlers()[0].netId), 1.0);
    EXPECT_EQ(Settlements_Food(550100), kArrivalRations);
    EXPECT_GE(Settlers_Arrival().nextTime, now + kArrivalMinGapSeconds);
    EXPECT_LE(Settlers_Arrival().nextTime, now + kArrivalMaxGapSeconds);
}

TEST(SettlerArrivalRules, SettlementTickIsThrottledAndConservesDt) {
    ArrivalRig rig;
    Settlers_Arrival().nextTime = 1e18;
    Settlements_Register(rig.world, 550100, 1001);
    Arrival_HostTick(rig.world, 0.4f);
    Arrival_HostTick(rig.world, 0.4f);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550100, 1001), 1.0); // under a second: no tick yet
    for (int i = 2; i < 250; ++i) Arrival_HostTick(rig.world, 0.4f);
    // 100 s unhoused (bed and rest unmet, 0.25 a day each), less at most the second still pending.
    EXPECT_NEAR(Settlements_Mood(550100, 1001), 1.0 - 0.5 * 100.0 / 1200.0, 0.5 / 1200.0);
}

TEST(SettlerArrivalRules, RecruitNeedsAWaitingSettlerAndABase) {
    {
        ArrivalRig bare(false);
        const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
        EXPECT_FALSE(Arrival_Recruit(bare.world, id));
        EXPECT_TRUE(Settlers()[0].waiting);
    }
    ArrivalRig rig;
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
    EXPECT_FALSE(Arrival_Recruit(rig.world, id + 1));
    EXPECT_TRUE(Arrival_Recruit(rig.world, id));
    EXPECT_FALSE(Settlers()[0].waiting);
    EXPECT_FALSE(Arrival_Recruit(rig.world, id)); // already joined
    EXPECT_EQ(Settlements_Food(550100), kArrivalRations);
}

TEST(SettlerArrivalRules, ClientDoesNothing) {
    ArrivalRig rig;
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
    Settlers_Arrival().nextTime = 0.0;
    const NetRole role = gNetRole;
    gNetRole = NetRole::Client;
    Arrival_HostTick(rig.world, 5.0f);
    EXPECT_FALSE(Arrival_Storyteller(rig.world, *rig.body));
    EXPECT_FALSE(Arrival_Recruit(rig.world, id));
    gNetRole = role;
    EXPECT_EQ(Settlers().size(), 1u);
    EXPECT_DOUBLE_EQ(Settlers_Arrival().nextTime, 0.0);
}

TEST(SettlerArrivalRules, APlotWithoutABedIsNotTheBase) {
    ArrivalRig rig(false);
    Plot* ruin = rig.body->plots->createAt(7u, { 100.0f, 0.0f, 0.0f });
    ruin->place(Part{ PartType::Table, { 0, 0, 0 }, 0, 0 });
    EXPECT_FALSE(Arrival_Storyteller(rig.world, *rig.body)); // the ruin alone: nowhere to arrive
    Arrival_HostTick(rig.world, 0.1f);
    EXPECT_LT(Settlers_Arrival().nextTime, 0.0);
    Plot* home = rig.body->plots->createAt(8u, { 0.0f, 100.0f, 0.0f });
    home->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
    ASSERT_TRUE(Arrival_Storyteller(rig.world, *rig.body));
    const Vector3 bed = Settler_GoalsFor(*rig.body).bed.at(0);
    EXPECT_LT(Vector3Distance(Settlers().back().pos.toFloat(), bed), 0.01f);
    EXPECT_LT(Vector3Distance(bed, { 0.0f, 100.0f, 0.0f }), 5.0f); // at home, not in the ruin
}

TEST(SettlerArrivalRules, NobodyArrivesAtTheCap) {
    ArrivalRig rig;
    while ((int)Settlers().size() < kSettlerCap) ASSERT_NE(Settler_SpawnAt("arrival", DVec3{}, false), 0u);
    EXPECT_FALSE(Arrival_Storyteller(rig.world, *rig.body));
    const double now = WorldTime();
    Settlers_Arrival().nextTime = now;
    Arrival_HostTick(rig.world, 0.1f);
    EXPECT_EQ((int)Settlers().size(), kSettlerCap);
    EXPECT_EQ(Settlements_Food(550100), 0);
    EXPECT_GE(Settlers_Arrival().nextTime, now + kArrivalMinGapSeconds); // skipped, not left due
}

#endif // RAYLIBGAME_UNIT_TESTS
