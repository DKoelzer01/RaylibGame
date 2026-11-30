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

TEST(StationRooms, AWireThroughAWallLeaks) {
    Plot p;
    BuildShell(p, 5, 5, 5);
    ASSERT_TRUE(p.remove(p.partAt({ 2, 0, 2 })));
    ASSERT_GE(p.place(Part{ PartType::Cable, { 2, 0, 2 }, 0, 0 }), 0);
    EXPECT_TRUE(Station_FindRooms(p).empty()); // a cable fills no air-tight cell
}
#endif
