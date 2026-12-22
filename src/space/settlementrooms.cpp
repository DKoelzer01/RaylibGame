// The room outline overlay and the unit tests of settlementrooms.h, whose room finding is header-only (#3775).
#include "settlementrooms.h"
#include "world.h"
#include <raymath.h>
#include <rlgl.h>
#include <map>

namespace {
struct RoomLines { SettlementRole role; std::vector<std::pair<Vector3, Vector3>> lines; };
struct RoomScan { uint32_t version = 0; double at = 0.0; bool damaged = false; std::vector<RoomLines> rooms; };
std::map<uint64_t, RoomScan> gScans; // by plot serial: a room scan floods the plot's whole box, not one a frame
int gDrawn = 0;
constexpr float kOutlineRange = 30.0f; // m from the camera to a plot's bounding sphere
constexpr Color kRoleColour[kRoleCount] = { LIGHTGRAY, SKYBLUE, ORANGE, LIME, VIOLET, BEIGE, GOLD };

const std::vector<RoomLines>& RoomsOf(const Plot& plot) {
    if (gScans.size() > 256) gScans.clear();
    const auto [it, fresh] = gScans.try_emplace(plot.serial.v);
    RoomScan& s = it->second;
    // Damage and repair don't bump the version, so a damaged plot is rescanned once a second, and once more when whole again.
    const bool damaged = !plot.damage.empty();
    if (fresh || s.version != plot.version || (damaged && GetTime() - s.at > 1.0) || (s.damaged && !damaged)) {
        s = { plot.version, GetTime(), damaged, {} };
        for (const SettlementRoom& r : Settlement_FindRooms(plot)) s.rooms.push_back({ r.role, Settlement_RoomOutline(r) });
    }
    return s.rooms;
}
}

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
            for (const RoomLines& r : RoomsOf(*plot)) {
                for (const auto& [a, b] : r.lines) DrawLine3D(a, b, kRoleColour[r.role]);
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
    EXPECT_TRUE(RoomsOf(p).empty());
    p.damage.clear(); // a repair erases the entry and leaves the version alone
    EXPECT_EQ(RoomsOf(p).size(), 1u);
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
