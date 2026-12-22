// (#3782) Civ milestones: evaluate room-role and settlers-housed lines the world state can decide.
#include "civmilestones.h"
#include "net.h"
#include "researchgate.h"
#include "settlementrooms.h"
#include "settlerbody.h"
#include "worldtypes.h"
#include "plots.h"
#include <algorithm>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {
double nextAt = -1.0;

// One plot's last room scan, reused while the plot is unchanged. Keyed by the plot instance's serial; not saved.
struct PlotScan { uint32_t version = 0; uint64_t farVersion = 0; int beds = 0; int roles[kRoleCount] = {}; };
std::map<uint64_t, PlotScan> scans;

PlotScan ScanPlot(const Plot& plot) {
    // (damage can be set without a version bump and unseals a wall, so a damaged plot is never reused)
    const auto it = scans.find(plot.serial.v);
    if (plot.damage.empty() && it != scans.end() && it->second.version == plot.version && it->second.farVersion == plot.farVersion) return it->second;
    PlotScan s{ plot.version, plot.farVersion };
    for (const SettlementRoom& r : Settlement_FindRooms(plot)) {
        if (r.role != kRoleNone) ++s.roles[r.role];
        if (r.role == kRoleBedroom && r.furniture[kRoleBedroom] >= 1) ++s.beds;
    }
    if (plot.damage.empty()) scans[plot.serial.v] = s;
    else scans.erase(plot.serial.v);
    return s;
}

SettlementRole RoleOf(const std::string& name) {
    if (name == "bedroom") return kRoleBedroom;
    if (name == "workshop") return kRoleWorkshop;
    if (name == "kitchen") return kRoleKitchen;
    if (name == "library") return kRoleLibrary;
    if (name == "storage") return kRoleStorage;
    if (name == "council") return kRoleCouncil;
    return kRoleNone;
}
}

void CivMilestones_Update(double nowSeconds) {
    if (gNetRole == NetRole::Client) return;
    if (nextAt - nowSeconds > 5.0) nextAt = -1.0; // (time went back)
    if (nowSeconds < nextAt) return;
    nextAt = nowSeconds + 3.0; // (a room scan floods a plot's whole bounding box: not twice a second)

    // Collect wanted rows from tiers 1..kLastMilestoneTier; a line already done for the marking team is dropped.
    const ResearchState& team = ResearchGate_Team();
    std::vector<std::pair<std::string, int>> roomRoleRows;   // (role, count)
    std::vector<int> settlersHousedRows;                     // N
    for (int tier = 1; tier <= kLastMilestoneTier; ++tier) {
        const TierMilestone* m = ResearchGate_Milestone(tier);
        if (!m) continue;
        for (int l = 0; l < (int)m->lines.size(); ++l) {
            if (team.milestoneDone.count({ tier, l })) continue;
            for (const MilestoneOption& o : m->lines[l].options) {
                // The six other civ kinds are not evaluated here.
                if (o.kind == "room-role") roomRoleRows.push_back({ o.what, o.count });
                else if (o.kind == "settlers-housed") settlersHousedRows.push_back(o.count);
            }
        }
    }
    if (roomRoleRows.empty() && settlersHousedRows.empty()) return;

    // A waiting survivor (#3778) has not joined, so is not housed.
    const int joined = (int)std::count_if(Settlers().begin(), Settlers().end(), [](const Settler& s) { return !s.waiting; });

    // Beds only matter once enough settlers exist for some settlers-housed row.
    bool wantBeds = false;
    for (int n : settlersHousedRows) wantBeds = wantBeds || joined >= n;

    // Count beds across all bodies with plots.
    int beds = 0;
    for (Planetoid* body : Planetoid::All()) {
        if (!body) continue;
        if (!body->plots) continue;
        for (auto& plot : body->plots->plots) {
            if (!plot) continue;
            // The flood fill covers the plot's whole bounding box, so it runs only where it can matter: a door and
            // enough furniture. A stall restarts a held E (#4761). One scan of a hollow box, -O1 unit build on a
            // loaded machine (not a release figure; DISABLED_ScanTiming): 64x32x64 400 ms, 128x32x128 2000 ms.
            bool hasDoor = false;
            int furniture[kRoleCount] = {};
            for (const Part& pt : plot->parts) {
                if (pt.type == PartType::Gate || IsHatchType(pt.type)) hasDoor = true;
                for (const FurnitureEntry& e : kFurniture) if (pt.type == e.type) { ++furniture[e.role]; break; }
            }
            bool canMatter = wantBeds && furniture[kRoleBedroom] > 0;
            for (const auto& [roleName, count] : roomRoleRows) {
                const SettlementRole role = RoleOf(roleName);
                canMatter = canMatter || (role != kRoleNone && furniture[role] >= count);
            }
            if (!hasDoor || !canMatter) continue;
            const PlotScan scan = ScanPlot(*plot);
            beds += scan.beds;
            // Check room-role rows against this plot's rooms.
            for (const auto& [roleName, count] : roomRoleRows) {
                const SettlementRole role = RoleOf(roleName);
                if (role == kRoleNone) continue; // unknown: skip
                if (scan.roles[role] >= count) ResearchGate_MarkCiv("room-role", roleName, count);
            }
        }
    }

    // settlers-housed: beds >= N and settler count >= N.
    for (int n : settlersHousedRows) {
        if (beds >= n && joined >= n) ResearchGate_MarkCiv("settlers-housed", "", n);
    }
}

void CivMilestones_Reset() { nextAt = -1.0; scans.clear(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "world.h"
#include "simclock.h"
#include <chrono>
#include <memory>

namespace {
// A hollow box of cubes, `nx` x `ny` x `nz` cells, from cell (0,0,0).
void BuildShell(Plot& p, int nx, int ny, int nz) {
    for (int z = 0; z < nz; ++z)
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x)
                if (x == 0 || y == 0 || z == 0 || x == nx - 1 || y == ny - 1 || z == nz - 1) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
}
// A 2x2 doorway in the x = 0 wall with a plain (walked-through, open) gate in it.
void AddGateDoor(Plot& p) {
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) p.remove(p.partAt({ 0, y, z }));
    p.place(Part{ PartType::Gate, { 0, 2, 2 }, 0, 0 });
}
}

TEST(CivMilestones, BedroomWithBedsAndDoorHousesSettlers) {
    ASSERT_TRUE(Research_Load()); ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear(); Settlers().clear();
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 1 | house | CIV\n", error)) << error;
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 7, 7, 7);
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bed, {1,1,1}, 0, 0 });
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "no settler yet";
    ASSERT_NE(Settler_SpawnAt("civ", DVec3{}, true), 0u);
    CivMilestones_Update(150.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "a waiting survivor is not housed";
    SettlerGoals g;
    g.bed = { Vector3{1.0f,1.0f,1.0f} };
    EXPECT_EQ(Settler_Spawn("civ", g), 1);
    CivMilestones_Update(200.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 1u);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

TEST(CivMilestones, BenchRoomIsAWorkshopRoom) {
    ASSERT_TRUE(Research_Load()); ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear(); Settlers().clear();
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | room-role workshop 1 | w | CIV\n", error)) << error;
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 7, 7, 7);
    plot->place(Part{ PartType::Bench, {2,2,2}, 0, 0 });
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "no door: no sealed room";
    AddGateDoor(*plot);
    CivMilestones_Update(200.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 1u);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

TEST(CivMilestones, AnEditedPlotIsScannedAgain) {
    ASSERT_TRUE(Research_Load()); ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear(); Settlers().clear();
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | room-role workshop 1 | w | CIV\n", error)) << error;
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 7, 7, 7);
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bench, {2,2,2}, 0, 0 });
    ASSERT_TRUE(plot->remove(plot->partAt({3,6,3}))); // a hole in the wall: no room
    CivMilestones_Update(100.0);
    CivMilestones_Update(200.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u);
    ASSERT_GE(plot->place(Part{ PartType::Cube, {3,6,3}, 0, 0 }), 0);
    CivMilestones_Update(300.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 1u);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

TEST(CivMilestones, ResetForcesReEvaluation) {
    ASSERT_TRUE(Research_Load()); ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear(); Settlers().clear();
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 1 | house | CIV\n", error)) << error;
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 7, 7, 7);
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bed, {1,1,1}, 0, 0 });
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "no settler";
    SettlerGoals g;
    g.bed = { Vector3{1.0f,1.0f,1.0f} };
    EXPECT_EQ(Settler_Spawn("civ", g), 1);
    CivMilestones_Update(100.1);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "throttled";
    CivMilestones_Reset();
    CivMilestones_Update(100.2);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 1u);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

TEST(CivMilestones, NullPlotAndTombstoneDoNotCrash) {
    ASSERT_TRUE(Research_Load()); ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear(); Settlers().clear();
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 1 | house | CIV\n", error)) << error;
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    plot->place(Part{ PartType::Cube, {1,1,1}, 0, 0 });
    plot->remove(plot->partAt({1,1,1}));    // tombstone: type==PartType::Count, its cells erased
    body->plots->plots.push_back(nullptr);  // null plot entry
    CivMilestones_Update(100.0);            // must not crash: null skipped, tombstone unreachable via cells
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

// Run with --gtest_also_run_disabled_tests: prints what one scan of a large plot takes, and a reused one.
TEST(CivMilestones, DISABLED_ScanTiming) {
    // 12x6x12 is a typical house (budget: under 1 ms a frame on the main thread).
    for (const Int3 size : { Int3{12, 6, 12}, Int3{32, 16, 32}, Int3{32, 32, 32}, Int3{64, 32, 64}, Int3{128, 32, 128} }) {
        PlotSet set;
        Plot* plot = set.createAt(1u, {0.0f,0.0f,0.0f});
        BuildShell(*plot, size.x, size.y, size.z);
        AddGateDoor(*plot);
        plot->place(Part{ PartType::Bench, {2,2,2}, 0, 0 });
        CivMilestones_Reset();
        const auto t0 = std::chrono::steady_clock::now();
        const PlotScan first = ScanPlot(*plot);
        const auto t1 = std::chrono::steady_clock::now();
        const PlotScan again = ScanPlot(*plot);
        const auto t2 = std::chrono::steady_clock::now();
        EXPECT_EQ(first.roles[kRoleWorkshop], 1);
        EXPECT_EQ(again.roles[kRoleWorkshop], 1);
        printf("ScanTiming %dx%dx%d%s, %d parts: scan %.3f ms, reused %.4f ms\n", size.x, size.y, size.z, size.x == 12 ? " (house)" : "", plot->partCount(),
               std::chrono::duration<double, std::milli>(t1 - t0).count(), std::chrono::duration<double, std::milli>(t2 - t1).count());
    }
    CivMilestones_Reset();
}
#endif
