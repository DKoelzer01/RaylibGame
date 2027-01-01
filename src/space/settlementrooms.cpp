// The room outline overlay and the unit tests of settlementrooms.h, whose room finding is header-only (#3775).
#include "settlementrooms.h"
#include "jobsystem.h"
#include "world.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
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
// A hollow box of cubes, `nx` x `ny` x `nz` cells, offset by (ox, oy, oz): the BuildShell boundary rule, shifted.
void BuildShellAt(Plot& p, int ox, int oy, int oz, int nx, int ny, int nz) {
    for (int z = 0; z < nz; ++z)
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x)
                if (x == 0 || y == 0 || z == 0 || x == nx - 1 || y == ny - 1 || z == nz - 1) p.place(Part{ PartType::Cube, { ox + x, oy + y, oz + z }, 0, 0 });
}
// A 2x2 doorway in the x = ox wall at y, z in 2..3 relative to (ox, oy, oz), with a plain gate at relative (0, 2, 2).
void AddGateDoorAt(Plot& p, int ox, int oy, int oz) {
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) p.remove(p.partAt({ ox, oy + y, oz + z }));
    p.place(Part{ PartType::Gate, { ox, oy + 2, oz + 2 }, 0, 0 });
}
// The pre-change whole-box scan, verbatim in behaviour: one box over every occupied cell, flood from its corner, then
// z, y, x scan. A cluster-box scan must return exactly what this returns.
std::vector<SettlementRoom> Reference_FindRooms(const Plot& plot, long long* visited = nullptr) {
    const SettlementCells& cells = plot.cells;
    const std::vector<Part>& plotParts = plot.parts;
    const std::unordered_map<int, float>& damage = plot.damage;
    std::vector<SettlementRoom> rooms;
    if (cells.empty()) return rooms;
    const auto [lo, hi] = Settlement_ScanBox(cells);
    auto seals = [&](Int3 c) {
        const auto it = cells.find(c);
        if (it == cells.end()) return false;
        const Part& p = plotParts[it->second.part];
        if (p.type == PartType::Gate || IsHatchType(p.type)) return true; // a door seals, open or shut
        if (!it->second.shape.full || PartPassesAir(p)) return false;
        const auto d = damage.find(it->second.part);
        return d == damage.end() || d->second < 1.0f;
    };
    auto isDoor = [&](Int3 c) {
        const auto it = cells.find(c);
        if (it == cells.end()) return false;
        const Part& p = plotParts[it->second.part];
        return p.type == PartType::Gate || IsHatchType(p.type);
    };
    std::unordered_set<Int3> seen;
    auto fill = [&](Int3 start, std::vector<Int3>& members) { // a stack fill of the non-sealing cells connected to `start`
        std::vector<Int3> stack{ start };
        seen.insert(start);
        members.push_back(start);
        while (!stack.empty()) {
            const Int3 c = stack.back();
            stack.pop_back();
            const Int3 n[6] = { { c.x + 1, c.y, c.z }, { c.x - 1, c.y, c.z }, { c.x, c.y + 1, c.z }, { c.x, c.y - 1, c.z }, { c.x, c.y, c.z + 1 }, { c.x, c.y, c.z - 1 } };
            for (const Int3& m : n) {
                if (m.x < lo.x || m.y < lo.y || m.z < lo.z || m.x > hi.x || m.y > hi.y || m.z > hi.z) continue;
                if (seals(m) || !seen.insert(m).second) continue;
                stack.push_back(m);
                members.push_back(m);
            }
        }
    };
    std::vector<Int3> outside;
    fill(lo, outside); // the outside: dropped, but its cells stay in `seen`
    for (int z = lo.z; z <= hi.z; ++z)
        for (int y = lo.y; y <= hi.y; ++y)
            for (int x = lo.x; x <= hi.x; ++x) {
                const Int3 c{ x, y, z };
                if (seals(c) || seen.count(c)) continue;
                SettlementRoom r;
                r.seed = c;
                fill(c, r.members);
                r.cells = (int)r.members.size();
                std::unordered_set<Int3> doors;
                const Int3 n[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
                for (const Int3& m : r.members)
                    for (const Int3& d : n) {
                        const Int3 f{ m.x + d.x, m.y + d.y, m.z + d.z };
                        if (isDoor(f)) doors.insert(f);
                    }
                if (doors.empty()) continue; // not a room: no door on its boundary
                r.doors = (int)doors.size();
                std::unordered_set<int> parts;
                for (const Int3& m : r.members) {
                    const auto it = cells.find(m);
                    if (it != cells.end()) parts.insert(it->second.part);
                    for (const Int3& d : n) {
                        const Int3 f{ m.x + d.x, m.y + d.y, m.z + d.z };
                        const auto fit = cells.find(f);
                        if (fit != cells.end()) parts.insert(fit->second.part);
                    }
                }
                for (int part : parts) {
                    const Part& p = plotParts[part];
                    for (const FurnitureEntry& e : kFurniture) {
                        if (p.type == e.type) {
                            r.furniture[e.role]++; // a part counts once, not per cell
                            break;
                        }
                    }
                }
                SettlementRole best = kRoleNone;
                int bestCount = 0;
                for (int i = 1; i < kRoleCount; ++i) {
                    if (r.furniture[i] > bestCount) {
                        bestCount = r.furniture[i];
                        best = (SettlementRole)i;
                    }
                }
                r.role = best;
                rooms.push_back(std::move(r));
            }
    if (visited) *visited = (long long)seen.size();
    return rooms;
}
// The cluster-box scan must match the whole-box reference exactly: size and order, and per room the seed, cell
// count, doors, role, furniture and the member set (compared as a sorted multiset: fill order may differ).
void ExpectSameRooms(const Plot& p) {
    const std::vector<SettlementRoom> actual = Settlement_FindRooms(p);
    const std::vector<SettlementRoom> expected = Reference_FindRooms(p);
    ASSERT_EQ(actual.size(), expected.size());
    auto byCoord = [](const Int3& a, const Int3& b) { return a.x != b.x ? a.x < b.x : (a.y != b.y ? a.y < b.y : a.z < b.z); };
    for (size_t i = 0; i < actual.size(); ++i) {
        EXPECT_EQ(actual[i].seed.x, expected[i].seed.x) << "room " << i;
        EXPECT_EQ(actual[i].seed.y, expected[i].seed.y) << "room " << i;
        EXPECT_EQ(actual[i].seed.z, expected[i].seed.z) << "room " << i;
        EXPECT_EQ(actual[i].cells, expected[i].cells) << "room " << i;
        EXPECT_EQ(actual[i].doors, expected[i].doors) << "room " << i;
        EXPECT_EQ(actual[i].role, expected[i].role) << "room " << i;
        for (int r = 0; r < kRoleCount; ++r) EXPECT_EQ(actual[i].furniture[r], expected[i].furniture[r]) << "room " << i << " role " << r;
        std::vector<Int3> a = actual[i].members, e = expected[i].members;
        std::sort(a.begin(), a.end(), byCoord);
        std::sort(e.begin(), e.end(), byCoord);
        ASSERT_EQ(a.size(), e.size()) << "room " << i;
        for (size_t j = 0; j < a.size(); ++j) {
            EXPECT_EQ(a[j].x, e[j].x) << "room " << i << " member " << j;
            EXPECT_EQ(a[j].y, e[j].y) << "room " << i << " member " << j;
            EXPECT_EQ(a[j].z, e[j].z) << "room " << i << " member " << j;
        }
    }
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

TEST(SettlementRooms, ClusterBoxesMatchWholeBoxScan) { // (#5346)
    { // (a) nested shells: an inner shell inside the outer interior.
        Plot p;
        BuildShellAt(p, 0, 0, 0, 11, 11, 11);
        AddGateDoorAt(p, 0, 0, 0);
        BuildShellAt(p, 3, 3, 3, 5, 5, 5);
        AddGateDoorAt(p, 3, 3, 3);
        ExpectSameRooms(p);
        EXPECT_EQ(Settlement_FindRooms(p).size(), 2u);
    }
    { // (b) pocket in a thick wall: the cavity's only door is the gate at (4, 3, 4).
        Plot p;
        BuildShell(p, 9, 9, 9);
        AddGateDoor(p);
        for (int z = 3; z <= 5; ++z)
            for (int y = 3; y <= 5; ++y)
                for (int x = 3; x <= 5; ++x)
                    if (!(x == 4 && y == 4 && z == 4)) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
        // A gate's 2x2 footprint from origin (4, 2, 4) covers (4, 3, 4) (the cavity's only door) and avoids the
        // cavity cell (4, 4, 4) itself. Clear its four footprint cubes first.
        for (const Int3 c : { Int3{ 4, 2, 4 }, Int3{ 4, 3, 4 }, Int3{ 4, 2, 5 }, Int3{ 4, 3, 5 } }) p.remove(p.partAt(c));
        ASSERT_GE(p.place(Part{ PartType::Gate, { 4, 2, 4 }, 0, 0 }), 0);
        ExpectSameRooms(p);
        const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p);
        ASSERT_EQ(rooms.size(), 2u);
        EXPECT_EQ(std::count_if(rooms.begin(), rooms.end(), [](const SettlementRoom& r) { return r.cells == 1 && r.seed.x == 4 && r.seed.y == 4 && r.seed.z == 4; }), 1);
    }
    { // (c) two shells far apart.
        Plot p;
        BuildShellAt(p, 0, 0, 0, 5, 5, 5);
        AddGateDoorAt(p, 0, 0, 0);
        BuildShellAt(p, 20, 0, 0, 5, 5, 5);
        AddGateDoorAt(p, 20, 0, 0);
        ExpectSameRooms(p);
        EXPECT_EQ(Settlement_FindRooms(p).size(), 2u);
    }
    { // (d) loose object in a hall.
        Plot p;
        BuildShell(p, 7, 7, 7);
        AddGateDoor(p);
        p.place(Part{ PartType::Cube, { 3, 3, 3 }, 0, 0 });
        ExpectSameRooms(p);
        EXPECT_EQ(Settlement_FindRooms(p).size(), 1u);
    }
}

TEST(SettlementRooms, VisitedCellsDoNotGrowWithTheGap) { // (#5346)
    // Two gated 5x5x5 shells: the gap between them is empty cells in neither cluster box, so widening it must
    // not change the number of cells visited, nor the rooms found.
    auto scan = [](int secondX, long long& visited) {
        Plot p;
        BuildShellAt(p, 0, 0, 0, 5, 5, 5);
        AddGateDoorAt(p, 0, 0, 0);
        BuildShellAt(p, secondX, 0, 0, 5, 5, 5);
        AddGateDoorAt(p, secondX, 0, 0);
        return Settlement_FindRooms(p.cells, p.parts, p.damage, &visited);
    };
    long long visitedNear = 0;
    long long visitedFar = 0;
    const std::vector<SettlementRoom> nearRooms = scan(12, visitedNear);
    const std::vector<SettlementRoom> farRooms = scan(40, visitedFar);
    EXPECT_EQ(visitedFar, visitedNear);
    EXPECT_EQ(nearRooms.size(), 2u);
    EXPECT_EQ(farRooms.size(), 2u);
    // Each room's cells/doors, in the same (cells, doors) order in both scans.
    auto byCellsDoors = [](const std::vector<SettlementRoom>& rooms) {
        std::vector<std::pair<int, int>> out;
        for (const SettlementRoom& r : rooms) out.emplace_back(r.cells, r.doors);
        std::sort(out.begin(), out.end());
        return out;
    };
    EXPECT_EQ(byCellsDoors(farRooms), byCellsDoors(nearRooms));
    // The x=40 whole box is mostly gap: the scan must visit under a third of it (the old flood visited ~all).
    Plot far;
    BuildShellAt(far, 0, 0, 0, 5, 5, 5);
    AddGateDoorAt(far, 0, 0, 0);
    BuildShellAt(far, 40, 0, 0, 5, 5, 5);
    AddGateDoorAt(far, 40, 0, 0);
    const auto [lo, hi] = Settlement_ScanBox(far.cells);
    const long long volume = (long long)(hi.x - lo.x + 1) * (hi.y - lo.y + 1) * (hi.z - lo.z + 1);
    EXPECT_LT(visitedFar * 3, volume);
}

TEST(SettlementRooms, VisitedCellsSparseVsDense) { // (#5346)
    { // (sparse) two gated 5x5x5 shells with a 30-cell gap in x (second at x=35): only the two small
      // cluster boxes are visited, far below the whole-box volume.
        Plot p;
        BuildShellAt(p, 0, 0, 0, 5, 5, 5);
        AddGateDoorAt(p, 0, 0, 0);
        BuildShellAt(p, 35, 0, 0, 5, 5, 5);
        AddGateDoorAt(p, 35, 0, 0);
        long long visited = 0;
        const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p.cells, p.parts, p.damage, &visited);
        const auto [lo, hi] = Settlement_ScanBox(p.cells);
        const long long volume = (long long)(hi.x - lo.x + 1) * (hi.y - lo.y + 1) * (hi.z - lo.z + 1);
        EXPECT_EQ(rooms.size(), 2u);
        EXPECT_LT(visited, 500);
        EXPECT_LT(visited * 4, volume);
        long long before = 0;
        Reference_FindRooms(p, &before);
        std::printf("visited cells, sparse: whole-box %lld, cluster boxes %lld\n", before, visited);
    }
    { // (dense) one gated 21x21x21 shell at the origin (interior 19^3 cells): one connected structure keeps
      // one big box, by design, so the visit count is large but the room count is one.
        Plot p;
        BuildShell(p, 21, 21, 21);
        AddGateDoor(p);
        long long visited = 0;
        const std::vector<SettlementRoom> rooms = Settlement_FindRooms(p.cells, p.parts, p.damage, &visited);
        EXPECT_GT(visited, 5000);
        EXPECT_EQ(rooms.size(), 1u);
        long long before = 0;
        Reference_FindRooms(p, &before);
        std::printf("visited cells, dense: whole-box %lld, cluster boxes %lld\n", before, visited);
    }
}

#endif // RAYLIBGAME_UNIT_TESTS
