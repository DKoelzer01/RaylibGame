// (#3782) Civ milestones: evaluate room-role and settlers-housed lines the world state can decide.
#include "civmilestones.h"
#include "net.h"
#include "playerrecord.h"
#include "researchgate.h"
#include "researchtab.h"
#include "settlementrooms.h"
#include "settlerbody.h"
#include "worldtypes.h"
#include "plots.h"
#include <algorithm>
#include <string>
#include <utility>
#include <vector>

namespace {
double nextAt = -1.0;

struct PlotScan { int beds = 0; int roles[kRoleCount] = {}; };

PlotScan ScanPlot(const Plot& plot) {
    PlotScan s;
    bool upToDate = false;
    const std::vector<SettlementRoom>& rooms = Settlement_Rooms(plot, 0.0, &upToDate);
    if (!upToDate) return s; // a mark is never undone: an older scan of a since-changed plot counts for nothing (#5611)
    for (const SettlementRoom& r : rooms) {
        if (r.role != kRoleNone) ++s.roles[r.role];
        if (r.role == kRoleBedroom && r.furniture[kRoleBedroom] >= 1) ++s.beds;
    }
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
    nextAt = nowSeconds + 3.0; // (a room scan floods each structure's bounding box: not twice a second)

    // Civ state is world-global, so every team is evaluated from one scan. Capture the entry selection first:
    // ResearchTab_Team() can create the solo team, so it must run before teamIds is collected. With no member
    // teams, evaluate the local team; a non-zero entry selection is always evaluated too.
    const int entrySelected = ResearchGate_SelectedTeam();
    const int local = entrySelected ? entrySelected : ResearchTab_Team();
    std::vector<int> teamIds;
    for (const TeamRecord& t : Teams_All()) if (!t.members.empty()) teamIds.push_back(t.id);
    if (teamIds.empty()) teamIds.push_back(local);
    else if (entrySelected && std::find(teamIds.begin(), teamIds.end(), entrySelected) == teamIds.end()) teamIds.push_back(entrySelected);
    // Union of wanted rows over all ids' undone lines; a line already done for a team is dropped for that team.
    std::vector<std::pair<std::string, int>> roomRoleRows;   // (role, count)
    std::vector<int> settlersHousedRows;                     // N
    for (int id : teamIds) {
        const ResearchState& team = Research_Team(id);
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
    }
    if (roomRoleRows.empty() && settlersHousedRows.empty()) return;

    // A waiting survivor (#3778) has not joined, so is not housed.
    const int joined = (int)std::count_if(Settlers().begin(), Settlers().end(), [](const Settler& s) { return !s.waiting; });

    // Beds only matter once enough settlers exist for some settlers-housed row.
    bool wantBeds = false;
    for (int n : settlersHousedRows) wantBeds = wantBeds || joined >= n;

    // Scan plots once, recording only facts: total beds, and the best (largest) room count per role.
    int beds = 0;
    int bestRoles[kRoleCount] = {};
    for (Planetoid* body : Planetoid::All()) {
        if (!body) continue;
        if (!body->plots) continue;
        for (auto& plot : body->plots->plots) {
            if (!plot) continue;
            // The flood fill covers the plot's whole bounding box, so it runs only where it can matter: a door and
            // enough furniture. A large box is scanned on a job (#5611): its beds and roles count from a later update,
            // and not while it keeps changing.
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
            for (int r = 0; r < kRoleCount; ++r) bestRoles[r] = std::max(bestRoles[r], scan.roles[r]);
        }
    }

    // Mark per team, on its own selection. Only the local team's marks toast; other teams mark silently.
    for (int id : teamIds) {
        ResearchGate_SelectTeam(id);
        for (int tier = 1; tier <= kLastMilestoneTier; ++tier) {
            const TierMilestone* m = ResearchGate_Milestone(tier);
            if (!m) continue;
            for (int l = 0; l < (int)m->lines.size(); ++l) {
                if (Research_Team(id).milestoneDone.count({ tier, l })) continue;
                for (const MilestoneOption& o : m->lines[l].options) {
                    if (o.kind == "room-role") {
                        const SettlementRole role = RoleOf(o.what);
                        if (role != kRoleNone && bestRoles[role] >= o.count) ResearchGate_MarkCiv("room-role", o.what, o.count, 0, id != local);
                    } else if (o.kind == "settlers-housed") {
                        if (beds >= o.count && joined >= o.count) ResearchGate_MarkCiv("settlers-housed", "", o.count, 0, id != local);
                    }
                }
            }
        }
    }
    ResearchGate_SelectTeam(entrySelected);
}

void CivMilestones_Reset() { nextAt = -1.0; Settlement_ResetRooms(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "world.h"
#include "jobsystem.h"
#include "simclock.h"
#include "gameui.h"
#include "menus.h"
#include <chrono>
#include <memory>
#include <thread>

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

TEST(CivMilestones, ALargeHallIsCountedFromAScanOnAJob) { // (#5611)
    ASSERT_TRUE(Research_Load()); ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear(); Settlers().clear();
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | room-role bedroom 1 | w | CIV\n", error)) << error;
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 16, 8, 16); // too large to scan in place
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bed, {1,1,1}, 0, 0 });
    const int inPlace = Settlement_InPlaceScans();
    CivMilestones_Reset();
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "the scan has not been read yet";
    while (!WorldJobs().idle()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    CivMilestones_Update(200.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 1u);
    EXPECT_EQ(Settlement_InPlaceScans(), inPlace);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

TEST(CivMilestones, AnOutdatedScanOfALargeHallMarksNothing) { // (#5611)
    ASSERT_TRUE(Research_Load()); ResearchGate_SelectTeam(7); Research_Team(7).milestoneDone.clear(); Settlers().clear();
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | room-role bedroom 1 | w | CIV\n", error)) << error;
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 16, 8, 16); // too large to scan in place
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bed, {1,1,1}, 0, 0 });
    const auto scan = [&] { // as the outlines would
        Settlement_Rooms(*plot);
        while (!WorldJobs().idle()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        return Settlement_Rooms(*plot).size();
    };
    CivMilestones_Reset();
    ASSERT_EQ(scan(), 1u);
    plot->damage[plot->partAt({3,7,3})] = 1.0f; // the roof is destroyed, with no version bump
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "scanned before the damage";
    while (!WorldJobs().idle()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    plot->damage.clear();
    CivMilestones_Reset();
    ASSERT_EQ(scan(), 1u);
    ASSERT_TRUE(plot->remove(plot->partAt({3,7,3}))); // the roof opens
    CivMilestones_Update(200.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u) << "scanned before the edit";
    while (!WorldJobs().idle()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    CivMilestones_Update(300.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 0u);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}

// Run with --gtest_also_run_disabled_tests: prints what one scan of a large plot takes, and what the call costs its thread.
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
        const size_t found = Settlement_FindRooms(*plot).size();
        const auto t1 = std::chrono::steady_clock::now();
        Settlement_Rooms(*plot);
        const auto t2 = std::chrono::steady_clock::now();
        EXPECT_EQ(found, 1u);
        printf("ScanTiming %dx%dx%d%s, %d parts: scan %.3f ms, Settlement_Rooms call %.3f ms\n", size.x, size.y, size.z, size.x == 12 ? " (house)" : "", plot->partCount(),
               std::chrono::duration<double, std::milli>(t1 - t0).count(), std::chrono::duration<double, std::milli>(t2 - t1).count());
    }
    CivMilestones_Reset();
}

TEST(CivMilestones, EveryJoinedTeamEarnsTheCivMilestone) {
    Teams_Reset(); ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 1 | house | CIV\n", error)) << error;
    const int a = Teams_Join("3907-a", "a", 0);
    const int b = Teams_Join("3907-b", "b", 0);
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 7, 7, 7);
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bed, {1,1,1}, 0, 0 });
    SettlerGoals g;
    g.bed = { Vector3{1.0f,1.0f,1.0f} };
    ASSERT_EQ(Settler_Spawn("civ", g), 1);
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(a).milestoneDone.count({1,0}), 1u);
    EXPECT_EQ(Research_Team(b).milestoneDone.count({1,0}), 1u);
    CivMilestones_Update(200.0);
    EXPECT_EQ(Research_Team(a).milestoneDone.size(), 1u);
    EXPECT_EQ(Research_Team(b).milestoneDone.size(), 1u);
    delete body; Settlers().clear(); Teams_Reset(); ResearchGate_LoadMilestones();
}

TEST(CivMilestones, TwoTeamsOnlyLocalToastsAndSelectionStaysZero) {
    Teams_Reset(); ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 1 | house | CIV\n", error)) << error;
    const int localTeam = Teams_Join(PlayerId_Local(), "local", 0);
    const int otherTeam = Teams_Join("3907-other", "other", 0);
    ASSERT_NE(localTeam, otherTeam);
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 7, 7, 7);
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bed, {1,1,1}, 0, 0 });
    SettlerGoals g;
    g.bed = { Vector3{1.0f,1.0f,1.0f} };
    ASSERT_EQ(Settler_Spawn("civ", g), 1);
    ResearchGate_SelectTeam(0);
    settings.showToasts = true;
    const int toastsBefore = GameUI_TestToastCount();
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(localTeam).milestoneDone.count({1,0}), 1u);
    EXPECT_EQ(Research_Team(otherTeam).milestoneDone.count({1,0}), 1u);
    EXPECT_EQ(GameUI_TestToastCount(), toastsBefore + 1) << "only the local team's mark toasts";
    EXPECT_EQ(ResearchGate_SelectedTeam(), 0);
    delete body; Settlers().clear(); Teams_Reset(); ResearchGate_LoadMilestones();
}

TEST(CivMilestones, SelectedTeamSevenIsKeptAndMarked) {
    Teams_Reset(); ASSERT_TRUE(Research_Load());
    std::string error;
    ASSERT_TRUE(ResearchGate_LoadMilestonesText("1 | Copper | - | text\n"
        "    milestone | settlers-housed 1 | house | CIV\n", error)) << error;
    ResearchGate_SelectTeam(7);
    Research_Team(7).milestoneDone.clear();
    auto* body = new Planetoid("civ", DVec3(0.0,0.0,0.0), {0,0,0}, 1.0f, 42u, 100.0f);
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->createAt(1u, {0.0f,0.0f,0.0f});
    BuildShell(*plot, 7, 7, 7);
    AddGateDoor(*plot);
    plot->place(Part{ PartType::Bed, {1,1,1}, 0, 0 });
    SettlerGoals g;
    g.bed = { Vector3{1.0f,1.0f,1.0f} };
    ASSERT_EQ(Settler_Spawn("civ", g), 1);
    CivMilestones_Reset();
    CivMilestones_Update(100.0);
    EXPECT_EQ(Research_Team(7).milestoneDone.count({1,0}), 1u);
    EXPECT_EQ(ResearchGate_SelectedTeam(), 7);
    delete body; Settlers().clear(); ResearchGate_SelectTeam(0); ResearchGate_LoadMilestones();
}
#endif
