// Settlements (#3777): the settlement registry: shared food stock, settler needs records, leaver list.
#include "settlements.h"
#include "settlementrooms.h"
#include "animals.h"
#include "worldtypes.h"
#include <algorithm>
#include <cmath>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <string>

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
void Settlements_Remove(uint64_t body, uint64_t settlerId) {
    auto it = gSettlements.find(body);
    if (it == gSettlements.end()) return;
    it->second.settlers.erase(settlerId);
    std::vector<uint64_t>& l = it->second.leavers;
    l.erase(std::remove(l.begin(), l.end(), settlerId), l.end());
}
void Settlements_DropOrphans(const std::function<bool(uint64_t)>& exists) {
    for (auto& e : gSettlements) {
        Settlement& s = e.second;
        for (auto it = s.settlers.begin(); it != s.settlers.end();) it = exists(it->first) ? std::next(it) : s.settlers.erase(it);
        s.leavers.erase(std::remove_if(s.leavers.begin(), s.leavers.end(), [&](uint64_t id) { return !exists(id); }), s.leavers.end());
    }
}
void Settlements_Reset() { gSettlements.clear(); Settlement_ResetRooms(); }

void Settlements_Save(FILE* f) {
    for (const auto& e : gSettlements) {
        fprintf(f, "settlement %llu %d %zu", (unsigned long long)e.first, e.second.food, e.second.settlers.size());
        for (const auto& r : e.second.settlers) fprintf(f, " %llu", (unsigned long long)r.first);
        fputc('\n', f);
    }
}
static bool NextULL(char*& p, unsigned long long& out) { // next decimal token; false if none or ERANGE overflow
    while (*p == ' ' || *p == '\t') ++p;
    char* end = nullptr;
    errno = 0;
    const unsigned long long v = strtoull(p, &end, 10);
    if (end == p || errno == ERANGE) return false;
    p = end; out = v; return true;
}
// A malformed line is rejected whole: nothing enters the registry until every field parsed.
// The line is consumed through its newline, so the caller's token loop always advances to the next line.
bool Settlements_LoadLine(FILE* f, const char* tok) {
    if (strcmp(tok, "settlement") != 0) return false;
    std::string rest; // (#3189) the whole line: one id per settler, so it has no fixed bound
    for (int c; (c = fgetc(f)) != EOF && c != '\n';) rest += (char)c; // byte-wise: a stray NUL cannot hide the newline
    char* p = rest.data();
    unsigned long long netId = 0, foodU = 0, count = 0, v = 0;
    if (!NextULL(p, netId) || !NextULL(p, foodU) || !NextULL(p, count) || foodU > 2147483647u) return true;
    std::vector<uint64_t> ids;
    for (unsigned long long i = 0; i < count; ++i) {
        if (!NextULL(p, v)) return true; // malformed: rejected, the registry is untouched
        ids.push_back(v);
    }
    while (*p == ' ' || *p == '\t') ++p;
    if (*p == '\r') ++p;
    if (p != rest.data() + rest.size()) return true; // trailing junk or an embedded NUL: malformed
    Settlement& s = gSettlements[netId];
    s.food = (int)foodU; // the save writes food >= 0; the registry never holds food below zero
    s.settlers.clear();
    s.leavers.clear();
    for (uint64_t id : ids) s.settlers[id]; // fresh record: mood 1.0; needs are derived, never saved
    return true;
}

static constexpr float kSafeRadius = 20.0f; // GUESS (#3777)

static double BodyDayLengthSeconds(const Planetoid& body) {
    const float spin = std::max({ std::fabs(body.spin.x), std::fabs(body.spin.y), std::fabs(body.spin.z) });
    return spin > 1e-6f ? 360.0 / (double)spin : 1200.0;
}

static bool PlotHasBedroom(const Plot& plot) {
    // The room scan floods each structure's bounding box (#4761, #5346): only where there is a door and a bed.
    bool door = false, bed = false;
    for (const Part& p : plot.parts) {
        door = door || p.type == PartType::Gate || IsHatchType(p.type);
        bed = bed || p.type == PartType::Bed;
    }
    if (!door || !bed) return false;
    for (const SettlementRoom& r : Settlement_Rooms(plot))
        if (r.role == kRoleBedroom && r.furniture[kRoleBedroom] >= 1) return true;
    return false;
}

// v0 housed: any plot of the body holds a bedroom-role room with at least one bed.
static bool BodyHasBedroom(const Planetoid& body) {
    if (!body.plots) return false;
    for (const auto& pl : body.plots->plots)
        if (pl && PlotHasBedroom(*pl)) return true;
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

bool Settlements_Unfed(uint64_t body, uint64_t settlerId) {
    const auto b = gSettlements.find(body);
    if (b == gSettlements.end() || b->second.food > 0) return false;
    const auto s = b->second.settlers.find(settlerId);
    const Planetoid* p = Planetoid::findNet(body);
    return p && s != b->second.settlers.end() && s->second.needs.hunger > BodyDayLengthSeconds(*p);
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
#include "jobsystem.h"
#include "world.h"
#include <chrono>
#include <thread>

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

TEST(Settlements, BedroomScanFollowsPlotEditsAndDamage) { // (#5270) the cached answer never goes stale
    BodyRig rig("cached", 550009);
    Settlements_Register(rig.world, 550009, 1001);
    BuildShell(rig.plot(), 7, 7, 7);
    AddGateDoor(rig.plot());
    ASSERT_GE(rig.plot().place(Part{ PartType::Bed, { 1, 1, 1 }, 0, 0 }), 0);
    const auto housed = [&] { Settlements_Tick(rig.world, 1.0); return Settlements_Env(550009, 1001).bedMet; };
    EXPECT_TRUE(housed());
    EXPECT_TRUE(housed()); // from the cache
    const int wall = rig.plot().partAt({ 3, 6, 3 });
    rig.plot().damage[wall] = 1.0f; // no version bump
    EXPECT_FALSE(housed());
    rig.plot().damage.clear();
    EXPECT_TRUE(housed());
    ASSERT_TRUE(rig.plot().remove(wall));
    EXPECT_FALSE(housed());
    ASSERT_GE(rig.plot().place(Part{ PartType::Cube, { 3, 6, 3 }, 0, 0 }), 0);
    EXPECT_TRUE(housed());
}

TEST(Settlements, ALargeBedroomHallHousesOnceItsJobLands) { // (#5611)
    BodyRig rig("hall", 550013);
    Settlements_Register(rig.world, 550013, 1001);
    BuildShell(rig.plot(), 16, 8, 16); // too large to scan in place
    AddGateDoor(rig.plot());
    ASSERT_GE(rig.plot().place(Part{ PartType::Bed, { 1, 1, 1 }, 0, 0 }), 0);
    const int inPlace = Settlement_InPlaceScans();
    const auto housed = [&] { Settlements_Tick(rig.world, 1.0); return Settlements_Env(550013, 1001).bedMet; };
    EXPECT_FALSE(housed()); // no scan has finished yet
    while (!WorldJobs().idle()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    EXPECT_TRUE(housed());
    ASSERT_GE(rig.plot().place(Part{ PartType::Cube, { 3, 1, 3 }, 0, 0 }), 0);
    EXPECT_TRUE(housed()); // the last scan stands while the next runs
    EXPECT_EQ(Settlement_InPlaceScans(), inPlace);
}

TEST(Settlements, RemoveAndDropOrphans) { // (#5270)
    Settlements_Reset();
    Scene& world = UnitTest::FieldOnlyScene();
    Settlements_Register(world, 550011, 1001);
    Settlements_Register(world, 550011, 1002);
    Settlements_Register(world, 550011, 1003);
    Settlements_AddFood(world, 550011, 2);
    Settlements_Remove(550011, 1001);
    Settlements_Remove(999, 1001); // unknown body: nothing
    EXPECT_DOUBLE_EQ(Settlements_Mood(550011, 1001), 0.0);
    Settlements_DropOrphans([](uint64_t id) { return id == 1003; });
    EXPECT_DOUBLE_EQ(Settlements_Mood(550011, 1002), 0.0);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550011, 1003), 1.0);
    EXPECT_EQ(Settlements_Food(550011), 2);
    Settlements_Reset();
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

TEST(Settlements, UnfedOnlyAfterADayWithoutAMealWithAnEmptyStock) { // (#3780)
    BodyRig rig("unfed", 550012);
    Settlements_Register(rig.world, 550012, 1001);
    Settlements_Tick(rig.world, 600.0);
    EXPECT_FALSE(Settlements_Unfed(550012, 1001)); // the stock is empty, but half a day since a meal
    Settlements_Tick(rig.world, 700.0);
    EXPECT_TRUE(Settlements_Unfed(550012, 1001));
    Settlements_AddFood(rig.world, 550012, 1);
    EXPECT_FALSE(Settlements_Unfed(550012, 1001)); // food is waiting
}

TEST(Settlements, SaveLoadRoundTrip) {
    Scene& world = UnitTest::FieldOnlyScene();
    Settlements_Reset();
    Settlements_Register(world, 550005, 1001);
    Settlements_Register(world, 550005, 1002);
    Settlements_Register(world, 550006, 2001);
    Settlements_AddFood(world, 550005, 7);
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    Settlements_Save(f);
    fflush(f);
    rewind(f);
    Settlements_Reset();
    EXPECT_EQ(Settlements_Food(550005), 0);
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(Settlements_LoadLine(f, tok)) << tok;
    fclose(f);
    EXPECT_EQ(Settlements_Food(550005), 7);
    EXPECT_EQ(Settlements_Food(550006), 0);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550005, 1001), 1.0); // fresh needs after load
    EXPECT_DOUBLE_EQ(Settlements_Mood(550005, 1002), 1.0);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550006, 2001), 1.0);
    Settlements_Reset();
}

TEST(Settlements, LongSaveLineRoundTrip) { // (#3189) longer than any one read buffer
    Scene& world = UnitTest::FieldOnlyScene();
    Settlements_Reset();
    constexpr uint64_t kFirst = 1000000000000ull, kCount = 600;
    for (uint64_t i = 0; i < kCount; ++i) Settlements_Register(world, 550007, kFirst + i);
    Settlements_AddFood(world, 550007, 3);
    Settlements_Register(world, 550008, 42); // the line after the long one
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    Settlements_Save(f);
    ASSERT_GT(ftell(f), 4096L * 2);
    rewind(f);
    Settlements_Reset();
    char tok[64];
    int lines = 0;
    while (fscanf(f, " %63s", tok) == 1) { ASSERT_TRUE(Settlements_LoadLine(f, tok)) << tok; ++lines; }
    fclose(f);
    EXPECT_EQ(lines, 2);
    EXPECT_EQ(Settlements_Food(550007), 3);
    for (uint64_t i = 0; i < kCount; ++i) EXPECT_DOUBLE_EQ(Settlements_Mood(550007, kFirst + i), 1.0);
    EXPECT_DOUBLE_EQ(Settlements_Mood(550008, 42), 1.0);
    Settlements_Reset();
}

TEST(Settlements, MalformedSettlementLineRejected) {
    Settlements_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    // one line with too few ids, one with an id too big for unsigned long long
    fputs("settlement 55 5 2\nsettlement 56 3 1 99999999999999999999999999\n", f);
    fflush(f);
    rewind(f);
    char tok[64];
    int lines = 0;
    while (fscanf(f, " %63s", tok) == 1) { EXPECT_TRUE(Settlements_LoadLine(f, tok)) << tok; ++lines; }
    fclose(f);
    EXPECT_EQ(lines, 2); // both lines consumed whole, the loop reached the next one
    EXPECT_EQ(Settlements_Food(55), 0); // rejected: no partial state
    EXPECT_EQ(Settlements_Food(56), 0);
    Settlements_Reset();
}

TEST(Settlements, NulByteInLineRejectedWithoutSwallowingTheNext) { // (#3189)
    Settlements_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    static const char data[] = "\0 57 1 0\n 58 2 0\0 x\n 59 3 0\n";
    ASSERT_EQ(fwrite(data, 1, sizeof data - 1, f), sizeof data - 1);
    rewind(f);
    for (int i = 0; i < 3; ++i) EXPECT_TRUE(Settlements_LoadLine(f, "settlement"));
    fclose(f);
    EXPECT_EQ(Settlements_Food(57), 0);
    EXPECT_EQ(Settlements_Food(58), 0);
    EXPECT_EQ(Settlements_Food(59), 3); // the line after the NULs loads
    Settlements_Reset();
}
#endif
