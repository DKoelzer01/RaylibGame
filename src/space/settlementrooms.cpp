// The room outline overlay and the unit tests of settlementrooms.h, whose room finding is header-only (#3775).
#include "settlementrooms.h"
#include "jobsystem.h"
#include "world.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <map>
#include <memory>

namespace {
struct ScanStamp { uint32_t version = 0; uint64_t farVersion = 0; bool damaged = false; double at = 0.0; std::vector<int> destroyed; };
struct ScanJob { std::atomic<bool> done{ false }; std::vector<SettlementRoom> rooms; };
struct PlotRooms {
    bool scanned = false;
    ScanStamp stamp;                // of `rooms`
    std::vector<SettlementRoom> rooms;
    std::shared_ptr<ScanJob> job;   // at most one a plot
    ScanStamp jobStamp;
};
std::map<uint64_t, PlotRooms> gScans; // by plot serial
int gInPlace = 0;
int gDrawn = 0;
constexpr float kOutlineRange = 30.0f; // m from the camera to a plot's bounding sphere
constexpr Color kRoleColour[kRoleCount] = { LIGHTGRAY, SKYBLUE, ORANGE, LIME, VIOLET, BEIGE, GOLD };

std::vector<SettlementRoom> ScanRooms(const SettlementCells& cells, const std::vector<Part>& parts, const std::unordered_map<int, float>& damage) {
    std::vector<SettlementRoom> rooms = Settlement_FindRooms(cells, parts, damage);
    for (SettlementRoom& r : rooms) {
        r.outline = Settlement_RoomOutline(r);
        std::vector<Int3>().swap(r.members);
    }
    return rooms;
}
// The parts out of action, sorted: all that a scan reads of `damage`.
std::vector<int> Destroyed(const std::unordered_map<int, float>& damage) {
    std::vector<int> out;
    for (const auto& [part, d] : damage) if (d >= 1.0f) out.push_back(part);
    std::sort(out.begin(), out.end());
    return out;
}
}

const std::vector<SettlementRoom>& Settlement_Rooms(const Plot& plot, double damagedAge, bool* upToDate) {
    if (gScans.size() > 1024) gScans.clear(); // (plots that are gone)
    PlotRooms& e = gScans[plot.serial.v];
    if (e.job && e.job->done.load()) {
        e.rooms = std::move(e.job->rooms);
        e.stamp = e.jobStamp;
        e.scanned = true;
        e.job.reset();
    }
    const auto answer = [&]() -> const std::vector<SettlementRoom>& {
        if (upToDate) *upToDate = e.scanned && e.stamp.version == plot.version && e.stamp.farVersion == plot.farVersion && e.stamp.destroyed == Destroyed(plot.damage);
        return e.rooms;
    };
    if (e.job) return answer();
    // Damage and repair don't bump the versions: a damaged plot goes stale with age, and once more when whole again.
    ScanStamp now{ plot.version, plot.farVersion, !plot.damage.empty(),
                   std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(), {} };
    const bool current = e.scanned && e.stamp.version == now.version && e.stamp.farVersion == now.farVersion && e.stamp.damaged == now.damaged;
    if (current && (!now.damaged || now.at - e.stamp.at < damagedAge)) return answer();
    long long volume = 0;
    if (!plot.cells.empty()) {
        const auto [lo, hi] = Settlement_ScanBox(plot.cells);
        volume = (long long)(hi.x - lo.x + 1) * (hi.y - lo.y + 1) * (hi.z - lo.z + 1);
    }
    if (volume <= kSettlementSyncCells) {
        now.destroyed = Destroyed(plot.damage);
        ++gInPlace;
        e.rooms = ScanRooms(plot.cells, plot.parts, plot.damage);
        e.stamp = now;
        e.scanned = true;
        return answer();
    }
    if (current && now.at - e.stamp.at < 1.0) return answer(); // damaged: not a copy and a job every tick
    // The job owns its copy: the plot may change or be freed under it. A flat list copies far faster than the map.
    struct Snapshot { std::vector<std::pair<Int3, Plot::CellRef>> cells; std::vector<Part> parts; std::unordered_map<int, float> damage; };
    auto snap = std::make_shared<const Snapshot>(Snapshot{ { plot.cells.begin(), plot.cells.end() }, plot.parts, plot.damage });
    e.job = std::make_shared<ScanJob>();
    now.destroyed = Destroyed(plot.damage);
    e.jobStamp = now;
    WorldJobs().submit(250.0f, [job = e.job, snap] {
        job->rooms = ScanRooms(SettlementCells(snap->cells.begin(), snap->cells.end()), snap->parts, snap->damage);
        job->done.store(true);
    });
    return answer();
}

void Settlement_ResetRooms() { gScans.clear(); }
int Settlement_InPlaceScans() { return gInPlace; }

int Settlement_RoomOutlinesDrawn() { return gDrawn; }

void Settlement_DrawRoomOutlines(Scene& world) {
    gDrawn = 0;
    rlDrawRenderBatchActive();
    rlDisableDepthTest();
    for (const Planetoid* body : Planetoid::All()) {
        if (!body->plots) continue;
        for (const auto& plot : body->plots->plots) {
            Vector3 centre{}; float radius = 0.0f;
            if (!plot || !plot->bounds(centre, radius)) continue;
            const Matrix m = plot->cellModel(*body, world.renderOrigin);
            if (Vector3Distance(world.camera.position, Vector3Transform(centre, m)) - radius > kOutlineRange) continue;
            rlPushMatrix();
            rlMultMatrixf(MatrixToFloat(m));
            for (const SettlementRoom& r : Settlement_Rooms(*plot, 1.0)) {
                for (const auto& [a, b] : r.outline) DrawLine3D(a, b, kRoleColour[r.role]);
                ++gDrawn;
            }
            rlDrawRenderBatchActive();
            rlPopMatrix();
        }
    }
    rlEnableDepthTest();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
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
// Two rooms in a box too large to scan in place (grown: 18 x 10 x 18 cells), one with a bed.
void BuildLargeHall(Plot& p) {
    BuildShell(p, 16, 8, 16);
    for (int z = 1; z <= 14; ++z)
        for (int y = 1; y <= 6; ++y) p.place(Part{ PartType::Cube, { 8, y, z }, 0, 0 });
    AddGateDoor(p);
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) p.remove(p.partAt({ 15, y, z }));
    p.place(Part{ PartType::Gate, { 15, 2, 2 }, 0, 0 });
    p.place(Part{ PartType::Bed, { 1, 1, 1 }, 0, 0 });
}
void WaitForJobs() {
    while (!WorldJobs().idle()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
}
// Occupies every worker until destroyed, so a scan job stays queued.
struct HeldPool {
    std::shared_ptr<std::atomic<bool>> open = std::make_shared<std::atomic<bool>>(false);
    HeldPool() {
        WaitForJobs();
        for (unsigned i = 0; i < WorldJobs().threadCount(); ++i)
            WorldJobs().submit(-1000.0f, [o = open] { while (!o->load()) std::this_thread::yield(); });
        while (WorldJobs().running() < (int)WorldJobs().threadCount()) std::this_thread::yield();
    }
    ~HeldPool() { open->store(true); WaitForJobs(); }
};
}

TEST(SettlementRooms, LargePlotIsScannedOnAJobWithTheSameResult) { // (#5611)
    Plot p;
    BuildLargeHall(p);
    const int inPlace = Settlement_InPlaceScans();
    EXPECT_TRUE(Settlement_Rooms(p).empty()); // no scan has finished yet
    WaitForJobs();
    const std::vector<SettlementRoom> got = Settlement_Rooms(p);
    EXPECT_EQ(Settlement_InPlaceScans(), inPlace);
    const std::vector<SettlementRoom> want = Settlement_FindRooms(p);
    ASSERT_EQ(want.size(), 2u);
    ASSERT_EQ(got.size(), want.size());
    for (size_t i = 0; i < want.size(); ++i) {
        EXPECT_EQ(got[i].cells, want[i].cells);
        EXPECT_EQ(got[i].doors, want[i].doors);
        EXPECT_EQ(got[i].role, want[i].role);
        EXPECT_TRUE(got[i].seed == want[i].seed);
        for (int r = 0; r < kRoleCount; ++r) EXPECT_EQ(got[i].furniture[r], want[i].furniture[r]);
        const auto lines = Settlement_RoomOutline(want[i]);
        ASSERT_EQ(got[i].outline.size(), lines.size());
        for (size_t l = 0; l < lines.size(); ++l) {
            EXPECT_FLOAT_EQ(got[i].outline[l].first.x, lines[l].first.x);
            EXPECT_FLOAT_EQ(got[i].outline[l].second.z, lines[l].second.z);
        }
    }
}

TEST(SettlementRooms, LargePlotKeepsItsLastScanWhileTheNextRuns) { // (#5611)
    Plot p;
    BuildLargeHall(p);
    Settlement_Rooms(p);
    WaitForJobs();
    ASSERT_EQ(Settlement_Rooms(p).size(), 2u);
    const int inPlace = Settlement_InPlaceScans();
    {
        HeldPool held;
        ASSERT_TRUE(p.remove(p.partAt({ 3, 7, 3 }))); // the first room's roof opens
        EXPECT_EQ(Settlement_Rooms(p).size(), 2u);
    }
    EXPECT_EQ(Settlement_Rooms(p).size(), 1u);
    p.damage[p.partAt({ 12, 7, 3 })] = 1.0f; // the second's too, with no version bump
    Settlement_Rooms(p);
    WaitForJobs();
    EXPECT_TRUE(Settlement_Rooms(p).empty());
    p.damage.clear();
    Settlement_Rooms(p);
    WaitForJobs();
    EXPECT_EQ(Settlement_Rooms(p).size(), 1u);
    EXPECT_EQ(Settlement_InPlaceScans(), inPlace);
}

TEST(SettlementRooms, ADamagedPlotIsScannedAgain) { // (#5611)
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    const int wall = p.partAt({ 2, 0, 2 });
    p.damage[wall] = 0.5f;
    ASSERT_EQ(Settlement_Rooms(p).size(), 1u);
    p.damage[wall] = 1.0f; // no version bump, and the plot was damaged before too
    EXPECT_TRUE(Settlement_Rooms(p).empty());
}

TEST(SettlementRooms, AnUnchangedPlotReusesItsScan) { // (#5611)
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    ASSERT_EQ(Settlement_Rooms(p).size(), 1u);
    const int inPlace = Settlement_InPlaceScans();
    EXPECT_EQ(Settlement_Rooms(p).size(), 1u);
    EXPECT_EQ(Settlement_InPlaceScans(), inPlace);
}

TEST(SettlementRooms, SealedBoxWithGateGivesOneRoom) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].cells, 27); // the 3 x 3 x 3 inside
    EXPECT_EQ(rooms[0].doors, 4);  // the gate's four cells
    EXPECT_EQ(rooms[0].role, kRoleNone);
}

TEST(SettlementRooms, OpenBoxLeaksWithAGate) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    ASSERT_TRUE(p.remove(p.partAt({ 2, 4, 2 }))); // a hole in the y = 4 wall: the room vents through it
    EXPECT_TRUE(Settlement_FindRooms(p).empty());
}

TEST(SettlementRooms, SealedBoxWithoutDoorIsNotARoom) {
    Plot p;
    BuildShell(p, 5, 5, 5); // enclosed, but no door cell on the boundary
    EXPECT_TRUE(Settlement_FindRooms(p).empty());
}

TEST(SettlementRooms, OpenHatchIsStillARoom) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) ASSERT_TRUE(p.remove(p.partAt({ 0, y, z })));
    ASSERT_GE(p.place(Part{ PartType::Hatch, { 0, 2, 2 }, 0, 1 }), 0); // material bit 0 = open: a door counts as a wall
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].cells, 27);
    EXPECT_EQ(rooms[0].doors, 4);
}

TEST(SettlementRooms, RooflessBoxIsNotARoom) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    for (int y = 0; y < 5; ++y) for (int x = 0; x < 5; ++x) ASSERT_TRUE(p.remove(p.partAt({ x, y, 4 }))); // no roof
    EXPECT_TRUE(Settlement_FindRooms(p).empty());
}

TEST(SettlementRooms, DestroyedWallIsNotARoom) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    p.damage[p.partAt({ 2, 0, 2 })] = 1.0f; // out of action: it no longer encloses
    EXPECT_TRUE(Settlement_FindRooms(p).empty());
}

TEST(SettlementRooms, FullRepairBringsTheOutlineBack) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    p.damage[p.partAt({ 2, 0, 2 })] = 1.0f;
    EXPECT_TRUE(Settlement_Rooms(p).empty());
    p.damage.clear(); // a repair erases the entry and leaves the version alone
    EXPECT_EQ(Settlement_Rooms(p).size(), 1u);
}

TEST(SettlementRooms, BedMakesABedroom) {
    Plot p;
    BuildShell(p, 7, 7, 7); // inside 5 x 5 x 5
    AddGateDoor(p);
    ASSERT_GE(p.place(Part{ PartType::Bed, { 1, 1, 1 }, 0, 0 }), 0); // cells x 1..2, y 1, z 1..4, all inside
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].role, kRoleBedroom);
    EXPECT_EQ(rooms[0].furniture[kRoleBedroom], 1); // the bed counts once, not per cell
}

TEST(SettlementRooms, AnvilAndKilnMakeAWorkshop) {
    Plot p;
    BuildShell(p, 7, 7, 7);
    AddGateDoor(p);
    ASSERT_GE(p.place(Part{ PartType::Anvil, { 2, 2, 2 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::Kiln, { 4, 4, 4 }, 0, 0 }), 0); // cells x 4..5, y 4..5, z 4..5, all inside
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].role, kRoleWorkshop);
    EXPECT_EQ(rooms[0].furniture[kRoleWorkshop], 2);
}

TEST(SettlementRooms, TieGoesToTheEarlierRole) {
    Plot p;
    BuildShell(p, 7, 7, 7);
    AddGateDoor(p);
    ASSERT_GE(p.place(Part{ PartType::Bed, { 1, 1, 1 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::Anvil, { 4, 4, 2 }, 0, 0 }), 0);
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].furniture[kRoleBedroom], 1);
    EXPECT_EQ(rooms[0].furniture[kRoleWorkshop], 1);
    EXPECT_EQ(rooms[0].role, kRoleBedroom); // 1 vs 1: the earlier role in kFurniture's order wins
}

TEST(SettlementRooms, TwoRoomsSharingAWall) {
    Plot p;
    BuildShell(p, 9, 5, 5);
    for (int z = 1; z <= 3; ++z)
        for (int y = 1; y <= 3; ++y) p.place(Part{ PartType::Cube, { 4, y, z }, 0, 0 }); // the shared wall at x = 4
    AddGateDoor(p); // door in the x = 0 wall
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) ASSERT_TRUE(p.remove(p.partAt({ 8, y, z })));
    ASSERT_GE(p.place(Part{ PartType::Gate, { 8, 2, 2 }, 0, 0 }), 0); // door in the x = 8 wall
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 2u);
    EXPECT_EQ(rooms[0].cells, 27);
    EXPECT_EQ(rooms[1].cells, 27);
    EXPECT_EQ(rooms[0].doors, 4);
    EXPECT_EQ(rooms[1].doors, 4);
}

TEST(SettlementRooms, TableAndSeatsMakeACouncil) {
    Plot p;
    BuildShell(p, 7, 7, 7);
    AddGateDoor(p);
    ASSERT_GE(p.place(Part{ PartType::Table, { 2, 2, 2 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::Seat, { 3, 2, 2 }, 0, 0 }), 0);
    ASSERT_GE(p.place(Part{ PartType::Seat, { 2, 3, 2 }, 0, 0 }), 0);
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].role, kRoleCouncil);         // two seats outvote the table's kitchen role
    EXPECT_EQ(rooms[0].furniture[kRoleCouncil], 2); // each seat counts once, not per cell
    EXPECT_EQ(rooms[0].furniture[kRoleKitchen], 1); // the table feeds the kitchen
}

TEST(SettlementRooms, ShelfMakesALibrary) {
    Plot p;
    BuildShell(p, 7, 7, 7);
    AddGateDoor(p);
    ASSERT_GE(p.place(Part{ PartType::Shelf, { 2, 2, 2 }, 0, 0 }), 0);
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].role, kRoleLibrary);
    EXPECT_EQ(rooms[0].furniture[kRoleLibrary], 1);
}

TEST(SettlementRooms, OutlineRunsRoundTheFloor) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    AddGateDoor(p);
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    const auto lines = Settlement_RoomOutline(rooms[0]);
    EXPECT_EQ(lines.size(), 12u); // a 3 x 3 floor: three cell edges a side
    for (const auto& [a, b] : lines) {
        EXPECT_NEAR(a.y, kCellSize + 0.03f, 1e-4f); // on the floor of the room, not the plot's
        EXPECT_FLOAT_EQ(a.y, b.y);
    }
}

TEST(SettlementRooms, BenchMakesAWorkshop) {
    Plot p;
    BuildShell(p, 7, 7, 7);
    AddGateDoor(p);
    ASSERT_GE(p.place(Part{ PartType::Bench, { 2, 2, 2 }, 0, 0 }), 0);
    const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].role, kRoleWorkshop);
    EXPECT_EQ(rooms[0].furniture[kRoleWorkshop], 1);
}

#endif // RAYLIBGAME_UNIT_TESTS
