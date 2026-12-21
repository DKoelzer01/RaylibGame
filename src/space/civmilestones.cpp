// (#3782) Civ milestones: evaluate room-role and settlers-housed lines the world state can decide.
#include "civmilestones.h"
#include "net.h"
#include "researchgate.h"
#include "settlementrooms.h"
#include "settlerbody.h"
#include "worldtypes.h"
#include "plots.h"
#include <map>
#include <algorithm>
#include <cstdio>
#include <raylib.h>
#include <string>
#include <utility>
#include <vector>

namespace {
double nextAt = -1.0;
}

void CivMilestones_Update(double nowSeconds) {
    if (gNetRole == NetRole::Client) return;
    if (nextAt - nowSeconds > 5.0) nextAt = -1.0; // (time went back)
    if (nowSeconds < nextAt) return;
    nextAt = nowSeconds + 3.0; // (a room scan floods every plot's whole bounding box: not twice a second)

    // Collect wanted rows from tiers 1..kLastMilestoneTier.
    std::vector<std::pair<std::string, int>> roomRoleRows;   // (role, count)
    std::vector<int> settlersHousedRows;                     // N
    for (int tier = 1; tier <= kLastMilestoneTier; ++tier) {
        const TierMilestone* m = ResearchGate_Milestone(tier);
        if (!m) continue;
        for (const MilestoneLine& line : m->lines) {
            for (const MilestoneOption& o : line.options) {
                // The six other civ kinds are not evaluated here.
                if (o.kind == "room-role") roomRoleRows.push_back({ o.what, o.count });
                else if (o.kind == "settlers-housed") settlersHousedRows.push_back(o.count);
            }
        }
    }
    if (roomRoleRows.empty() && settlersHousedRows.empty()) return;

    // Count beds across all bodies with plots.
    int beds = 0;
    for (Planetoid* body : Planetoid::All()) {
        if (!body) continue;
        if (!body->plots) continue;
        for (auto& plot : body->plots->plots) {
            if (!plot) continue;
            bool hasDoor = false; // a room needs a door: a plot with none has no rooms, so skip the flood fill
            for (const Part& pt : plot->parts) if (pt.type == PartType::Gate || IsHatchType(pt.type)) { hasDoor = true; break; }
            if (!hasDoor) continue;
            const std::vector<SettlementRoom> rooms = Settlement_FindRooms(*plot);
            { Int3 lo{ 1 << 30, 1 << 30, 1 << 30 }, hi{ -(1 << 30), -(1 << 30), -(1 << 30) }; std::map<int, int> ty; for (const auto& kv : plot->cells) { lo = { std::min(lo.x, kv.first.x), std::min(lo.y, kv.first.y), std::min(lo.z, kv.first.z) }; hi = { std::max(hi.x, kv.first.x), std::max(hi.y, kv.first.y), std::max(hi.z, kv.first.z) }; } for (const Part& q : plot->parts) ++ty[(int)q.type];
              printf("CIVLOG sim=%.2f wall=%.3f plot=%u parts=%d cells=%d box=%dx%dx%d rooms=%d types", nowSeconds, GetTime(), plot->id, (int)plot->parts.size(), (int)plot->cells.size(), hi.x - lo.x + 1, hi.y - lo.y + 1, hi.z - lo.z + 1, (int)rooms.size()); for (auto& [k, n] : ty) printf(" %d:%d", k, n); printf("\n"); }
            // Count rooms per role.
            std::map<SettlementRole, int> roleCounts;
            for (const SettlementRoom& r : rooms) {
                if (r.role != kRoleNone) ++roleCounts[r.role];
                if (r.role == kRoleBedroom && r.furniture[kRoleBedroom] >= 1) ++beds;
            }
            // Check room-role rows against this plot's rooms.
            for (const auto& [roleName, count] : roomRoleRows) {
                SettlementRole role = kRoleNone;
                if (roleName == "bedroom") role = kRoleBedroom;
                else if (roleName == "workshop") role = kRoleWorkshop;
                else if (roleName == "kitchen") role = kRoleKitchen;
                else if (roleName == "library") role = kRoleLibrary;
                else if (roleName == "storage") role = kRoleStorage;
                else if (roleName == "council") role = kRoleCouncil;
                else continue; // unknown: skip
                if (roleCounts[role] >= count) ResearchGate_MarkCiv("room-role", roleName, count);
            }
        }
    }

    // settlers-housed: beds >= N and settler count >= N.
    for (int n : settlersHousedRows) {
        if (beds >= n && (int)Settlers().size() >= n) ResearchGate_MarkCiv("settlers-housed", "", n);
    }
}

void CivMilestones_Reset() { nextAt = -1.0; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "world.h"
#include "simclock.h"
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
#endif
