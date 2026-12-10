// (#3563) Thin walls: a v2 wall bu (2 x 2 cells) keeps only its outer cell layer, built of 1-cell Cubes.
#include "structplan.h"

#include <array>
#include <set>
#include <string>
#include <vector>

namespace {

// A bu in the building's bu grid on storey k: 'W' a wall bu, 'I' inside (a walling volume of a storey above k
// covers the cell; a porch or a gantry has no wall), else 'O' open air.
char Cls(const SpMass& m, const std::set<std::array<int, 3>>& walls, int k, int x, int y) {
    if (walls.count({ k, x, y })) return 'W';
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        const SpRect& r = m.volumes[v];
        if (m.kinds[v] != "porch" && m.kinds[v] != "gantry" && m.storeys[v] > k
            && x >= r.x && x < r.x + r.w && y >= r.y && y < r.y + r.h) return 'I';
    }
    return 'O';
}

// Which half of a 2-cell run the wall keeps: 0 the first, 1 the second; fallback when both or neither side is open.
int Layer(char neg, char pos, int fallback) {
    if (neg == 'O' && pos != 'O') return 0;
    if (pos == 'O' && neg != 'O') return 1;
    return fallback;
}

// Mask bits of a 2-cell row (cz == l) or column (cx == l); bit (cx + 2 * cz), l 0 the first cell, 1 the second.
int RowMask(int l) { return l == 0 ? 3 : 12; }
int ColMask(int l) { return l == 0 ? 5 : 10; }

} // namespace

bool SpThinExterior(const SpMass& m, const std::set<std::array<int, 3>>& walls, int k, int bx, int by) {
    return Cls(m, walls, k, bx - 1, by) == 'O' || Cls(m, walls, k, bx + 1, by) == 'O'
        || Cls(m, walls, k, bx, by - 1) == 'O' || Cls(m, walls, k, bx, by + 1) == 'O';
}

int SpThinKeepMask(const SpMass& m, const std::set<std::array<int, 3>>& walls, int k, int bx, int by) {
    const char nx = Cls(m, walls, k, bx - 1, by), px = Cls(m, walls, k, bx + 1, by);
    const char nz = Cls(m, walls, k, bx, by - 1), pz = Cls(m, walls, k, bx, by + 1);
    const bool armsX = nx == 'W' || px == 'W'; // another wall bu runs along x through this one
    const bool armsZ = nz == 'W' || pz == 'W'; // another wall bu runs along z through this one
    if (!armsX && !armsZ) return 15; // a lone wall bu keeps its whole 2 x 2 top
    if (armsX && !armsZ) return RowMask(Layer(nz, pz, 0)); // only one cell layer survives, on the open side in z
    if (armsZ && !armsX) return ColMask(Layer(nx, px, 0));
    // A cross keeps one layer per axis; with both sides walled it reads the layer off the arm bu that is walled
    // along one axis only (a wall ending there shows which cell layer the corner is).
    int lz = Layer(nz, pz, -1);
    if (lz < 0) {
        for (int ax : { bx - 1, bx + 1 }) { // -x first, in a fixed order
            if (Cls(m, walls, k, ax, by) != 'W') continue;
            if (Cls(m, walls, k, ax, by - 1) == 'W' || Cls(m, walls, k, ax, by + 1) == 'W') continue;
            lz = Layer(Cls(m, walls, k, ax, by - 1), Cls(m, walls, k, ax, by + 1), 0);
            break;
        }
    }
    if (lz < 0) lz = 0;
    int lx = Layer(nx, px, -1);
    if (lx < 0) {
        for (int ay : { by - 1, by + 1 }) { // -y first, in a fixed order
            if (Cls(m, walls, k, bx, ay) != 'W') continue;
            if (Cls(m, walls, k, bx - 1, ay) == 'W' || Cls(m, walls, k, bx + 1, ay) == 'W') continue;
            lx = Layer(Cls(m, walls, k, bx - 1, ay), Cls(m, walls, k, bx + 1, ay), 0);
            break;
        }
    }
    if (lx < 0) lx = 0;
    return RowMask(lz) | ColMask(lx);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#3563) The keep mask of a 6 x 5 bu main block: its perimeter plus a partition at x = 3, y 1..3.
TEST(StructThin, KeepMask) {
    SpMass m;
    m.volumes = { SpRect{ 0, 0, 6, 5 } };
    m.kinds = { "main" };
    m.storeys = { 1 };
    m.w = 6;
    m.h = 5;
    std::set<std::array<int, 3>> walls;
    for (int x = 0; x < 6; ++x) { walls.insert({ 0, x, 0 }); walls.insert({ 0, x, 4 }); }
    for (int y = 0; y < 5; ++y) { walls.insert({ 0, 0, y }); walls.insert({ 0, 5, y }); }
    walls.insert({ 0, 3, 1 });
    walls.insert({ 0, 3, 2 });
    walls.insert({ 0, 3, 3 });

    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 2, 0), 3);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 2, 4), 12);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 0, 2), 5);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 5, 2), 10);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 0, 0), 7);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 5, 4), 14);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 0, 4), 13);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 5, 0), 11);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 3, 2), 5);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 3, 0), 7);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 3, 4), 13);

    // A wall bu with no other wall bu beside it keeps all four cells.
    const std::set<std::array<int, 3>> lone = { { 0, 2, 2 } };
    EXPECT_EQ(SpThinKeepMask(m, lone, 0, 2, 2), 15);

    // A porch volume beside the south wall carries no wall, so that wall still reads the open side.
    m.volumes.push_back(SpRect{ 2, -2, 2, 2 });
    m.kinds.push_back("porch");
    m.storeys.push_back(1);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 2, 0), 3);

    EXPECT_TRUE(SpThinExterior(m, walls, 0, 2, 0));
    EXPECT_TRUE(SpThinExterior(m, walls, 0, 0, 0));
    EXPECT_FALSE(SpThinExterior(m, walls, 0, 3, 2));
}
#endif // RAYLIBGAME_UNIT_TESTS
