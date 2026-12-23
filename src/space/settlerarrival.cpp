// Settler arrival rules (#3778 part 2): the definitions of settlerarrival.h.
#include "settlerarrival.h"
#include "audio.h"      // Audio_GetListener
#include "gamerng.h"
#include "gameui.h"
#include "hostserver.h" // (#5576) Host_SettlementSay
#include "netproto.h"   // (#5576) kNetRecruit*
#include "net.h"
#include "playerinput.h" // the Use key's name for the prompt
#include "scene.h"
#include "settlementfood.h" // (#3780) the fields and mills feed the stock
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
static std::string sPrompt;
std::function<void(uint64_t)> gRecruitRequest;

// (#5576) A line about `body`'s settlement: on this screen, and to the joined players it concerns.
static void Say(const Planetoid& body, const char* text) {
    GameUI_Toast(text);
    Host_SettlementSay(body, text);
}

void Arrival_Reset() { sPending = 0.0; sPrompt.clear(); }

// A body settlers can arrive at: a player founded a plot on it (Settler_BasePlot) and it stays put.
static bool IsBase(const Planetoid& b) { return b.netId != 0 && !b.vehicle && !b.freeFall && Settler_BasePlot(b); }

// The body with the settlers' base: the best of each body's base plots.
static Planetoid* BestBase(Scene& world) {
    Planetoid* best = nullptr;
    for (auto& o : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && IsBase(*p))
            if (!best || Settler_BetterBase(*Settler_BasePlot(*p), *Settler_BasePlot(*best))) best = p;
    return best;
}

// The cells of `plot` that a part, a microblock or a belt or tube run takes.
static bool CellTaken(const Plot& plot, Int3 c) {
    if (plot.partAt(c) >= 0 || plot.micro.count(c)) return true;
    for (const ConduitRun& run : plot.belts)
        for (const CInt3& s : Conduit_Slots(run)) // 8 slots a cell edge
            if ((s.x >> 3) == c.x && (s.y >> 3) == c.y && (s.z >> 3) == c.z) return true;
    return false;
}

// A cell a settler can stand in: clear up to their head (1.8 m), on the plot's ground level or on something.
static bool CanStand(const Plot& plot, Int3 c) {
    for (int h = 0; h < 4; ++h)
        if (CellTaken(plot, { c.x, c.y + h, c.z })) return false;
    return c.y == 0 || CellTaken(plot, { c.x, c.y - 1, c.z });
}

// The settler position (the feet) for a cell: the middle of its bottom face, 1 cm up so it counts as that cell.
static DVec3 FeetIn(const Plot& plot, Int3 c) {
    return DVec3(plot.toBody({ (c.x + 0.5f) * kCellSize, c.y * kCellSize + 0.01f, (c.z + 0.5f) * kCellSize }));
}

// Where an arrival stands: on the floor beside a bed of the base plot, else beside its first part. Not in the bed's own
// cell: route finding sees a settler there as walled in. With no free floor within 4 m, on top of that cell's column.
static DVec3 BasePoint(const Planetoid& body) {
    const Plot& plot = *Settler_BasePlot(body); // IsBase: there is one
    const SettlerGoals& goals = Settler_GoalsFor(body);
    Int3 c{ 0, 0, 0 };
    if (!goals.bed.empty()) c = plot.cellAt(plot.toPlot(goals.bed.front()));
    else
        for (const Part& part : plot.parts)
            if (part.type != PartType::Count) { c = part.origin; break; }
    for (int r = 0; r <= 8; ++r) // nearest ring of cells first
        for (int dx = -r; dx <= r; ++dx)
            for (int dz = -r; dz <= r; ++dz) {
                const Int3 at{ c.x + dx, c.y, c.z + dz };
                if ((abs(dx) == r || abs(dz) == r) && CanStand(plot, at)) return FeetIn(plot, at);
            }
    while (CellTaken(plot, c)) ++c.y;
    return FeetIn(plot, c);
}

static void Join(Scene& world, const Planetoid& body, uint64_t netId) {
    Settlements_Register(world, body.netId, netId);
    SettlementFood_Serve(body.netId); // (#3780) from now on the body's millstones work for it
    Settlements_AddFood(world, body.netId, kArrivalRations);
}

bool Arrival_Storyteller(Scene& world, Planetoid& body) {
    if (!Net_IsAuthority() || !IsBase(body)) return false;
    const uint64_t id = Settler_SpawnAt(body.name, BasePoint(body), false);
    if (!id) return false;
    Join(world, body, id);
    Say(body, "A settler has arrived");
    return true;
}

uint8_t Arrival_Ask(Scene& world, uint64_t netId, const Planetoid*& heardOn, DVec3& askedAt) {
    heardOn = nullptr;
    if (!Net_IsAuthority()) return 0;
    Settler* s = nullptr;
    for (Settler& o : Settlers())
        if (o.netId == netId && o.waiting) { s = &o; break; }
    if (!s) return 0;
    Planetoid* home = nullptr; // the survivor's body
    for (auto& o : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == s->body) { home = p; break; }
    heardOn = home;
    askedAt = s->pos; // where the survivor was asked
    if (!home || !IsBase(*home)) return BestBase(world) ? kNetRecruitNoBaseHere : kNetRecruitNoBase;
    s->pos = BasePoint(*home);
    s->waiting = false;
    Join(world, *home, netId);
    return kNetRecruitJoined;
}

void Arrival_Hear(uint8_t code, const Planetoid* home, DVec3 askedAt) {
    const char* line = code == kNetRecruitJoined ? "The survivor joins your settlement"
        : code == kNetRecruitNoBaseHere ? "You need a base on this world first" : "You need a base first";
    DVec3 heardAt{}; // world space
    if (home) heardAt = home->toWorldD(askedAt);
    // (#4024) the player asked for this: a subtitle, no pop-up. Arrive and leave keep a toast (the player may not see them).
    Subtitles_Event(line, true, home ? &heardAt : nullptr, Audio_GetListener());
}

bool Arrival_Recruit(Scene& world, uint64_t netId) {
    const Planetoid* home = nullptr;
    DVec3 askedAt{};
    const uint8_t code = Arrival_Ask(world, netId, home, askedAt);
    if (code) Arrival_Hear(code, home, askedAt);
    return code == kNetRecruitJoined;
}

uint64_t Arrival_AimedSurvivor(Scene& world, DVec3 eye, Vector3 dir) {
    for (const Settler& s : Settlers()) {
        if (!s.waiting) continue;
        for (auto& o : world.objects) {
            auto* p = dynamic_cast<Planetoid*>(o.get());
            if (!p || p->name != s.body) continue;
            const Vector3 up = p->dirToWorld(Vector3Normalize(s.pos.toFloat()));
            const Vector3 to = Vector3Add((p->toWorldD(s.pos) - eye).toFloat(), Vector3Scale(up, 1.1f)); // the chest
            const float along = Vector3DotProduct(to, dir);
            if (along > 0.0f && Vector3Length(to) <= kAskReach && Vector3Length(Vector3Subtract(to, Vector3Scale(dir, along))) <= kAskAim)
                return s.netId;
            break;
        }
    }
    return 0;
}

bool Arrival_UseKey(Scene& world, DVec3 eye, Vector3 dir) {
    const uint64_t id = Arrival_AimedSurvivor(world, eye, dir);
    if (!id) return false;
    if (Net_IsAuthority()) Arrival_Recruit(world, id);
    else if (gRecruitRequest) gRecruitRequest(id); // (#5576)
    return true;
}

void Arrival_UpdatePrompt(Scene& world, DVec3 eye, Vector3 dir, bool canUse) {
    if (canUse && Arrival_AimedSurvivor(world, eye, dir))
        sPrompt = std::string(PlayerInput_KeyName(PlayerInput_Binding(Act::Use))) + ": ask to join";
    else sPrompt.clear();
}

const std::string& Arrival_Prompt() { return sPrompt; }

void Arrival_DrawPrompt() {
    if (sPrompt.empty()) return;
    const int x = GetScreenWidth() / 2 + 20, y = GetScreenHeight() / 2 + 40; // where the machine panels sit
    DrawRectangle(x - 8, y - 6, MeasureText(sPrompt.c_str(), 16) + 16, 28, Fade(BLACK, 0.55f));
    DrawText(sPrompt.c_str(), x, y, 16, RAYWHITE);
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
    Planetoid* base = BestBase(world);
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
            const bool unfed = Settlements_Unfed(p->netId, id); // (#3780) asked while the record is there
            Settlements_Remove(p->netId, id);
            if (Settler_Remove(id)) Say(*p, unfed ? "A settler has left: there was no food" : "A settler has left");
        }
    }
}

void Arrival_HostTick(Scene& world, float dt) {
    if (!Net_IsAuthority()) return;
    if (!Settlers_Arrival().survivorPlaced) PlaceSurvivor(world);
    RunStoryteller(world);
    sPending += dt;
    if (sPending < 1.0) return;
    SettlementFood_Tick(world, sPending); // (#3780) first: flour ground now can be eaten on this tick
    TickSettlements(world, sPending);
    SettlementFood_Notify(); // after the leavers, so their message is not written over
    sPending = 0.0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "settlersched.h"
#include "unit_helpers.h"

namespace {
// One body with a player's plot holding a bed and no spin (a 1200 s day); the survivor already placed.
struct ArrivalRig {
    Scene& world;
    Planetoid* body;
    explicit ArrivalRig(bool plot = true) : world(UnitTest::FieldOnlyScene()) {
        SettlerSched_Reset(); Settlements_Reset(); SettlementFood_Reset(); Arrival_Reset();
        world.objects.clear();
        body = new Planetoid("arrival", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
        body->netId = 550100;
        body->plots = std::make_unique<PlotSet>();
        if (plot) body->plots->found({ 0.0f, 100.0f, 0.0f })->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
        world.objects.push_back(std::unique_ptr<Object>(body));
        Settlers_Arrival().survivorPlaced = true;
    }
    ~ArrivalRig() { SettlerSched_Reset(); Settlements_Reset(); SettlementFood_Reset(); Arrival_Reset(); world.objects.clear(); }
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

static std::string FoodSaveLines() {
    FILE* f = UnitTest::ScratchFile();
    if (!f) return "no scratch file";
    SettlementFood_Save(f);
    rewind(f);
    char buf[256] = {};
    const size_t n = fread(buf, 1, sizeof buf - 1, f);
    fclose(f);
    return std::string(buf, n);
}

TEST(SettlerArrivalRules, AJoinMakesTheBodysMillsServeTheSettlement) { // (#3780)
    ArrivalRig rig;
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
    EXPECT_EQ(FoodSaveLines(), "");
    ASSERT_TRUE(Arrival_Recruit(rig.world, id));
    EXPECT_EQ(FoodSaveLines(), "settlefood 550100 0 -1.0 0 0 0 0 0.0\n");
    SettlementFood_Reset();
    ASSERT_TRUE(Arrival_Storyteller(rig.world, *rig.body));
    EXPECT_EQ(FoodSaveLines(), "settlefood 550100 0 -1.0 0 0 0 0 0.0\n");
}

TEST(SettlerArrivalRules, LeavingForLackOfFoodSaysSo) { // (#3780)
    for (const bool fed : { false, true }) {
        ArrivalRig rig; // a bed in the open: nobody is housed
        ASSERT_TRUE(Arrival_Storyteller(rig.world, *rig.body));
        Settlers_Arrival().nextTime = 1e18;
        Settlements_AddFood(rig.world, 550100, fed ? 100 : -kArrivalRations);
        for (int i = 0; i < 2000 && !Settlers().empty(); ++i) Arrival_HostTick(rig.world, 60.0f);
        ASSERT_TRUE(Settlers().empty());
        EXPECT_EQ(GameUI_TestLastToast(), fed ? "A settler has left" : "A settler has left: there was no food");
    }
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

static Plot* FoundWith(PlotSet& set, Vector3 at, int beds) {
    Plot* p = set.found(at);
    p->place(Part{ PartType::Table, { 0, 0, 0 }, 0, 0 });
    for (int i = 0; i < beds; ++i) p->place(Part{ PartType::Bed, { 3 + 3 * i, 0, 0 }, 0, 0 });
    return p;
}

TEST(SettlerArrivalRules, AnUnfoundedPlotIsNoBaseEvenWithBeds) {
    ArrivalRig rig(false);
    Plot* ruin = rig.body->plots->createAt(50u, { 100.0f, 0.0f, 0.0f });
    ruin->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
    EXPECT_EQ(Settler_BasePlot(*rig.body), nullptr);
    EXPECT_TRUE(Settler_GoalsFor(*rig.body).bed.empty());
    EXPECT_FALSE(Arrival_Storyteller(rig.world, *rig.body));
    Arrival_HostTick(rig.world, 0.1f);
    EXPECT_LT(Settlers_Arrival().nextTime, 0.0);
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
    // The log is one line per text and an earlier test leaves this one in it: put it there without a direction, so only
    // the recruit below (which gives the survivor's position) can make it directional.
    Subtitles_Event("You need a base first", true, nullptr, Audio_GetListener());
    bool directional = true;
    ASSERT_TRUE(Subtitles_DebugLine("You need a base first", nullptr, &directional));
    ASSERT_FALSE(directional);
    EXPECT_FALSE(Arrival_Recruit(rig.world, id));
    ASSERT_TRUE(Subtitles_DebugLine("You need a base first", nullptr, &directional));
    EXPECT_TRUE(directional);
    Plot* home = FoundWith(*rig.body->plots, { 0.0f, 100.0f, 0.0f }, 0);
    EXPECT_EQ(Settler_BasePlot(*rig.body), home); // no bed needed, and the ruin's bed does not count
    ASSERT_TRUE(Arrival_Recruit(rig.world, id));
    EXPECT_LT(Vector3Distance(Settlers()[0].pos.toFloat(), { 0.0f, 100.0f, 0.0f }), 5.0f);
    ASSERT_TRUE(Arrival_Storyteller(rig.world, *rig.body));
    EXPECT_LT(Vector3Distance(Settlers().back().pos.toFloat(), { 0.0f, 100.0f, 0.0f }), 5.0f);
}

TEST(SettlerArrivalRules, MostBedsWinsAndATieGoesToTheFirstFounded) {
    ArrivalRig rig(false);
    PlotSet& set = *rig.body->plots;
    Plot* bare = FoundWith(set, { 100.0f, 0.0f, 0.0f }, 0);
    Plot* bare2 = FoundWith(set, { -100.0f, 0.0f, 0.0f }, 0);
    ASSERT_GT(bare2->founded, bare->founded);
    EXPECT_EQ(Settler_BasePlot(*rig.body), bare); // no beds anywhere
    Plot* one = FoundWith(set, { 0.0f, 100.0f, 0.0f }, 1);
    EXPECT_EQ(Settler_BasePlot(*rig.body), one);
    Plot* two = FoundWith(set, { 0.0f, 0.0f, 100.0f }, 2);
    FoundWith(set, { 0.0f, 0.0f, -100.0f }, 2);
    EXPECT_EQ(Settler_BasePlot(*rig.body), two);
    EXPECT_EQ(Settler_GoalsFor(*rig.body).bed.size(), 2u);
}

// A second body after the rig's in world.objects.
static Planetoid* SecondBody(Scene& world) {
    Planetoid* b = new Planetoid("arrival2", DVec3(1000.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    b->netId = 550101;
    b->plots = std::make_unique<PlotSet>();
    world.objects.push_back(std::unique_ptr<Object>(b));
    return b;
}

TEST(SettlerArrivalRules, MostBedsWinsAcrossBodies) {
    ArrivalRig rig(false);
    Planetoid* other = SecondBody(rig.world);
    FoundWith(*rig.body->plots, { 0.0f, 100.0f, 0.0f }, 1);
    FoundWith(*other->plots, { 0.0f, 100.0f, 0.0f }, 2);
    Settlers_Arrival().nextTime = WorldTime(); // the storyteller: one base for all bodies
    Arrival_HostTick(rig.world, 0.1f);
    ASSERT_EQ(Settlers().size(), 1u);
    EXPECT_EQ(Settlers()[0].body, "arrival2");
}

TEST(SettlerArrivalRules, ATieAcrossBodiesGoesToTheFirstFounded) {
    ArrivalRig rig(false);
    Planetoid* other = SecondBody(rig.world);
    const Plot* earlier = FoundWith(*other->plots, { 0.0f, 100.0f, 0.0f }, 1);
    const Plot* later = FoundWith(*rig.body->plots, { 0.0f, 100.0f, 0.0f }, 1);
    ASSERT_LT(earlier->founded, later->founded);
    Settlers_Arrival().nextTime = WorldTime(); // the storyteller: one base for all bodies
    Arrival_HostTick(rig.world, 0.1f);
    ASSERT_EQ(Settlers().size(), 1u);
    EXPECT_EQ(Settlers()[0].body, "arrival2");
}

TEST(SettlerArrivalRules, ARecruitNeedsABaseOnTheSurvivorsBody) {
    ArrivalRig rig(false);
    Planetoid* other = SecondBody(rig.world);
    FoundWith(*other->plots, { 0.0f, 100.0f, 0.0f }, 2);
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
    const char* why = "You need a base on this world first";
    // As above: an undirected copy first, so only the recruit below can make the line directional.
    Subtitles_Event(why, true, nullptr, Audio_GetListener());
    bool directional = true;
    ASSERT_TRUE(Subtitles_DebugLine(why, nullptr, &directional));
    ASSERT_FALSE(directional);
    EXPECT_FALSE(Arrival_Recruit(rig.world, id));
    ASSERT_TRUE(Subtitles_DebugLine(why, nullptr, &directional));
    EXPECT_TRUE(directional);
    EXPECT_TRUE(Settlers()[0].waiting);
    EXPECT_EQ(Settlers()[0].body, "arrival");
    EXPECT_EQ(Settlements_Food(550101), 0);
    FoundWith(*rig.body->plots, { 0.0f, 100.0f, 0.0f }, 0);
    ASSERT_TRUE(Arrival_Recruit(rig.world, id)); // the same survivor, asked again
    EXPECT_FALSE(Settlers()[0].waiting);
    EXPECT_EQ(Settlers()[0].body, "arrival");
    EXPECT_EQ(Settlements_Food(550100), kArrivalRations);
}

TEST(SettlerArrivalRules, ARecruitStaysOnTheirBodyWhenAnotherHasTheBetterBase) {
    ArrivalRig rig(false);
    Planetoid* other = SecondBody(rig.world);
    FoundWith(*other->plots, { 0.0f, 100.0f, 0.0f }, 2);
    FoundWith(*rig.body->plots, { 100.0f, 0.0f, 0.0f }, 0);
    FoundWith(*rig.body->plots, { 0.0f, 100.0f, 0.0f }, 1); // the best on the survivor's body
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
    ASSERT_TRUE(Arrival_Recruit(rig.world, id));
    EXPECT_EQ(Settlers()[0].body, "arrival");
    EXPECT_LT(Vector3Distance(Settlers()[0].pos.toFloat(), { 0.0f, 100.0f, 0.0f }), 15.0f);
    EXPECT_EQ(Settlements_Food(550100), kArrivalRations);
    EXPECT_EQ(Settlements_Food(550101), 0);
}

TEST(SettlerArrivalRules, TheBasePlotFollowsBedsAndFoundingAfterAQuery) {
    ArrivalRig rig(false);
    PlotSet& set = *rig.body->plots;
    Plot* first = FoundWith(set, { 100.0f, 0.0f, 0.0f }, 1);
    Plot* second = FoundWith(set, { 0.0f, 100.0f, 0.0f }, 0);
    EXPECT_EQ(Settler_BasePlot(*rig.body), first);
    ASSERT_GE(second->place(Part{ PartType::Bed, { 3, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(second->place(Part{ PartType::Bed, { 6, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(Settler_BasePlot(*rig.body), second); // beds changed
    Plot* ruin = set.createAt(50u, { 0.0f, 0.0f, 100.0f });
    for (int i = 0; i < 3; ++i) ASSERT_GE(ruin->place(Part{ PartType::Bed, { 3 * i, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(Settler_BasePlot(*rig.body), second);
    PlotSet::MarkFounded(*ruin); // changes no version
    EXPECT_EQ(Settler_BasePlot(*rig.body), ruin);
}

TEST(SettlerArrivalRules, OnlyANearWaitingSurvivorInViewCanBeAsked) {
    ArrivalRig rig;
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{ 0.0, 100.0, 0.0 }, true);
    const DVec3 eye{ 0.0, 101.6, 2.0 };
    const Vector3 at = Vector3Normalize({ 0.0f, -0.5f, -2.0f }); // at the chest
    EXPECT_EQ(Arrival_AimedSurvivor(rig.world, eye, at), id);
    EXPECT_EQ(Arrival_AimedSurvivor(rig.world, eye, Vector3Negate(at)), 0u);       // behind
    EXPECT_EQ(Arrival_AimedSurvivor(rig.world, eye, { 1.0f, 0.0f, 0.0f }), 0u);    // beside
    EXPECT_EQ(Arrival_AimedSurvivor(rig.world, DVec3{ 0.0, 101.6, 5.0 }, Vector3Normalize({ 0.0f, -0.5f, -5.0f })), 0u); // far
    Arrival_UpdatePrompt(rig.world, eye, at, false);
    EXPECT_TRUE(Arrival_Prompt().empty());
    Arrival_UpdatePrompt(rig.world, eye, at, true);
    EXPECT_NE(Arrival_Prompt().find("ask to join"), std::string::npos);
    const NetRole role = gNetRole;
    gNetRole = NetRole::Client;
    EXPECT_EQ(Arrival_AimedSurvivor(rig.world, eye, at), id); // (#5576) a client aims at its mirrored survivor
    EXPECT_TRUE(Arrival_UseKey(rig.world, eye, at));          // and the press is theirs; the host decides
    gNetRole = role;
    EXPECT_TRUE(Settlers()[0].waiting);
    EXPECT_TRUE(Arrival_UseKey(rig.world, eye, at));
    EXPECT_FALSE(Settlers()[0].waiting);
    EXPECT_FALSE(Arrival_UseKey(rig.world, eye, at)); // joined: nothing to ask
}

TEST(SettlerArrivalRules, AJoinedClientsKeyAsksTheHost) { // (#5576)
    ArrivalRig rig;
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{ 0.0, 100.0, 0.0 }, true);
    uint64_t asked = 0;
    gRecruitRequest = [&](uint64_t netId) { asked = netId; };
    const NetRole role = gNetRole;
    gNetRole = NetRole::Client;
    EXPECT_TRUE(Arrival_UseKey(rig.world, DVec3{ 0.0, 101.6, 2.0 }, Vector3Normalize({ 0.0f, -0.5f, -2.0f })));
    gNetRole = role;
    gRecruitRequest = nullptr;
    EXPECT_EQ(asked, id);
    EXPECT_TRUE(Settlers()[0].waiting); // the client changes nothing itself
}

TEST(SettlerArrivalRules, ARefusedAskStillTakesTheKeyPress) {
    ArrivalRig rig(false);
    Settler_SpawnAt("arrival", DVec3{ 0.0, 100.0, 0.0 }, true);
    EXPECT_TRUE(Arrival_UseKey(rig.world, DVec3{ 0.0, 101.6, 2.0 }, Vector3Normalize({ 0.0f, -0.5f, -2.0f })));
    EXPECT_TRUE(Settlers()[0].waiting);
}

TEST(SettlerArrivalRules, AnArrivalStandsClearOfMicroblocksAndBelts) {
    for (const bool belt : { false, true }) {
        ArrivalRig rig(false);
        Plot* plot = rig.body->plots->found({ 0.0f, 100.0f, 0.0f });
        if (belt) ASSERT_NE(plot->addBelt({ 0, ConduitKind::Belt, "belt", kBeltWidth, { { 2, 0, 2 }, { 6, 0, 2 } } }), 0);
        else ASSERT_TRUE(plot->microApply(MicroEdit{ { 0, 0, 0 }, { 16, 16, 16 }, 1, true }).changed);
        ASSERT_TRUE(Arrival_Storyteller(rig.world, *rig.body));
        const Vector3 at = Settlers().back().pos.toFloat();
        const Int3 c = plot->cellAt(plot->toPlot(at));
        EXPECT_EQ(c.y, 0) << (belt ? "belt" : "micro");
        EXPECT_TRUE(c.x != 0 || c.z != 0) << (belt ? "belt" : "micro"); // cell (0, 0, 0) holds it
    }
}

TEST(SettlerArrivalRules, ArrivalsAndRecruitsStandOnTheFloorBesideTheBed) {
    ArrivalRig rig;
    const Plot& plot = *rig.body->plots->plots.front();
    ASSERT_TRUE(Arrival_Storyteller(rig.world, *rig.body));
    const uint64_t id = Settler_SpawnAt("arrival", DVec3{}, true);
    ASSERT_TRUE(Arrival_Recruit(rig.world, id));
    ASSERT_EQ(Settlers().size(), 2u);
    for (const Settler& s : Settlers()) {
        const Vector3 at = plot.toPlot(s.pos.toFloat());
        EXPECT_GT(at.y, 0.0f);
        EXPECT_LT(at.y, 0.05f);                     // the feet, on the floor the bed stands on
        EXPECT_LT(plot.partAt(plot.cellAt(at)), 0); // not inside the bed: no route leaves a part's cell
    }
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
