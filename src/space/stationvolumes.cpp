// Station_FindRooms (stationvolumes.h) is header-only; this file holds its unit tests (#1275).
#include "stationvolumes.h"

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
}

TEST(StationRooms, ClosedShellHoldsOneRoom) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    const std::vector<AirRoom> rooms = Station_FindRooms(p);
    ASSERT_EQ(rooms.size(), 1u);
    EXPECT_EQ(rooms[0].cells, 27); // the 3 x 3 x 3 inside
    EXPECT_NEAR(rooms[0].volume, 27 * 0.125f, 1e-6f); // 0.5 m cells
}

TEST(StationRooms, ARemovedWallCellVentsTheRoom) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    ASSERT_TRUE(p.remove(p.partAt({ 2, 0, 2 })));
    EXPECT_TRUE(Station_FindRooms(p).empty());
}

TEST(StationRooms, ADestroyedWallStopsHoldingAir) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    const int wall = p.partAt({ 2, 0, 2 });
    p.damage[wall] = 0.5f; // hurt, still tight
    EXPECT_EQ(Station_FindRooms(p).size(), 1u);
    p.damage[wall] = 1.0f; // out of action: it stays attached but leaks
    EXPECT_TRUE(Station_FindRooms(p).empty());
}

TEST(StationRooms, AWallBetweenMakesTwoRooms) {
    Plot p;
    BuildShell(p, 9, 5, 5);
    for (int z = 1; z <= 3; ++z)
        for (int y = 1; y <= 3; ++y) p.place(Part{ PartType::Cube, { 4, y, z }, 0, 0 });
    const std::vector<AirRoom> rooms = Station_FindRooms(p);
    ASSERT_EQ(rooms.size(), 2u);
    EXPECT_EQ(rooms[0].cells, 27);
    EXPECT_EQ(rooms[1].cells, 27);
}

TEST(StationRooms, ASolidBlockAndAnEmptyPlotHaveNoRooms) {
    Plot p;
    for (int z = 0; z < 3; ++z)
        for (int y = 0; y < 3; ++y)
            for (int x = 0; x < 3; ++x) p.place(Part{ PartType::Cube, { x, y, z }, 0, 0 });
    EXPECT_TRUE(Station_FindRooms(p).empty());
    Plot empty;
    EXPECT_TRUE(Station_FindRooms(empty).empty());
}

TEST(StationRooms, FirstScanStartsAtOneAtmosphere) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    const std::vector<AirRoom> rooms = Station_FindRooms(p);
    const std::vector<float> pr = Station_CarryPressure({}, {}, rooms, true);
    ASSERT_EQ(pr.size(), 1u);
    EXPECT_FLOAT_EQ(pr[0], 1.0f);
}

TEST(StationRooms, AVentedRoomSealedAgainStartsEmpty) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    const Part hole = p.parts[p.partAt({ 2, 0, 2 })];
    ASSERT_TRUE(p.remove(p.partAt({ 2, 0, 2 })));
    const std::vector<AirRoom> open = Station_FindRooms(p);
    EXPECT_TRUE(open.empty());
    ASSERT_GE(p.place(hole), 0); // patched: the room is back, with nothing in it
    const std::vector<AirRoom> sealed = Station_FindRooms(p);
    const std::vector<float> pr = Station_CarryPressure(open, {}, sealed, false);
    ASSERT_EQ(pr.size(), 1u);
    EXPECT_FLOAT_EQ(pr[0], 0.0f);
}

TEST(StationRooms, ANewWallKeepsTheAirOnBothSides) {
    Plot p;
    BuildShell(p, 9, 5, 5);
    const std::vector<AirRoom> before = Station_FindRooms(p);
    ASSERT_EQ(before.size(), 1u);
    for (int z = 1; z <= 3; ++z)
        for (int y = 1; y <= 3; ++y) p.place(Part{ PartType::Cube, { 4, y, z }, 0, 0 });
    const std::vector<AirRoom> after = Station_FindRooms(p);
    ASSERT_EQ(after.size(), 2u);
    const std::vector<float> pr = Station_CarryPressure(before, { 0.8f }, after, false);
    EXPECT_FLOAT_EQ(pr[0], 0.8f);
    EXPECT_FLOAT_EQ(pr[1], 0.8f);
}

TEST(StationRooms, ASolidGateHoldsAirAPlainOneLeaks) {
    Plot p;
    BuildShell(p, 9, 9, 9);
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) ASSERT_TRUE(p.remove(p.partAt({ 0, y, z }))); // a 1 m doorway in the x = 0 wall
    const int gate = p.place(Part{ PartType::Gate, { 0, 2, 2 }, 0, 0 }); // a plain gate: a thin board, walked through
    ASSERT_GE(gate, 0);
    EXPECT_TRUE(Station_FindRooms(p).empty());
    ASSERT_TRUE(p.remove(gate));
    ASSERT_GE(p.place(Part{ PartType::Gate, { 0, 2, 2 }, 0, 1 }), 0); // material 1: a vault door, solid, shut
    EXPECT_EQ(Station_FindRooms(p).size(), 1u);
}

TEST(StationRooms, AShutHatchHoldsAirAnOpenOneLeaks) {
    Plot p;
    BuildShell(p, 9, 9, 9);
    for (int z = 2; z <= 3; ++z) for (int y = 2; y <= 3; ++y) ASSERT_TRUE(p.remove(p.partAt({ 0, y, z }))); // a 1 m doorway in the x = 0 wall
    const int hatch = p.place(Part{ PartType::Hatch, { 0, 2, 2 }, 0, 1 }); // material bit 0 = open
    ASSERT_GE(hatch, 0);
    EXPECT_TRUE(Station_FindRooms(p).empty()); // open: the room is vented
    p.parts[hatch].material = 0; // shut
    EXPECT_EQ(Station_FindRooms(p).size(), 1u);
}

TEST(StationRooms, AWireThroughAWallLeaks) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    ASSERT_TRUE(p.remove(p.partAt({ 2, 0, 2 })));
    ASSERT_GE(p.place(Part{ PartType::Cable, { 2, 0, 2 }, 0, 0 }), 0);
    EXPECT_TRUE(Station_FindRooms(p).empty()); // a cable fills no air-tight cell
}
TEST(StationRooms, ASealedRoomRefillsTowardOneAtm) {
    float p = 0.0f, reserve = 1000.0f;
    for (int i = 0; i < 250; ++i) { // 25 s in 0.1 s steps
        Station_StepRoomAir(p, 0.1f, true, 10.0f, reserve);
        ASSERT_GE(p, 0.0f); // never negative
    }
    EXPECT_FLOAT_EQ(p, 1.0f); // 0.05 atm/s over 25 s: reaches 1 atm
    EXPECT_NEAR(reserve, 990.0f, 0.01f); // 10 m^3 from empty to 1 atm
    Station_StepRoomAir(p, 1.0f, true, 10.0f, reserve);
    EXPECT_FLOAT_EQ(p, 1.0f); // capped at 1.0
    Station_StepRoomAir(p, 1.0f, false, 10.0f, reserve);
    EXPECT_FLOAT_EQ(p, 1.0f); // not supplied: unchanged
}

TEST(StationRooms, ARepairedRoomRefillsThroughTheCore) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    const Part hole = p.parts[p.partAt({ 2, 0, 2 })];
    ASSERT_TRUE(p.remove(p.partAt({ 2, 0, 2 })));
    EXPECT_TRUE(Station_FindRooms(p).empty()); // vented: no room
    ASSERT_GE(p.place(hole), 0); // patched back
    const std::vector<AirRoom> sealed = Station_FindRooms(p);
    ASSERT_EQ(sealed.size(), 1u);
    std::vector<float> pr = Station_CarryPressure({}, {}, sealed, false); // patched: starts empty
    ASSERT_EQ(pr.size(), 1u);
    EXPECT_FLOAT_EQ(pr[0], 0.0f);
    float reserve = 100.0f;
    for (int i = 0; i < 200 && pr[0] < 0.5f; ++i) Station_StepRoomAir(pr[0], 0.1f, true, sealed[0].volume, reserve);
    EXPECT_GE(pr[0], 0.5f); // supplied: refilled to breathable
}

TEST(StationRooms, RefillDrainsTheReserveToZeroAndStops) { // (#1275)
    float p = 0.0f, reserve = 4.0f; // m^3: 0.4 atm of a 10 m^3 room
    for (int i = 0; i < 300; ++i) Station_StepRoomAir(p, 0.1f, true, 10.0f, reserve);
    EXPECT_NEAR(p, 0.4f, 1e-4f);
    EXPECT_NEAR(reserve, 0.0f, 1e-4f);
    Station_StepRoomAir(p, 1.0f, true, 10.0f, reserve);
    EXPECT_NEAR(p, 0.4f, 1e-4f); // empty: nothing more
}
#endif
