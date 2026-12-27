#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516 planet gate 1) The cube-sphere of the terrain stack (sphere.h).
#include <gtest/gtest.h>
#include <set>
#include "sphere.h"

namespace {

using namespace stack;

// Every node once, neighbours the same from both sides with the same length, 8 of them (6 at the 8 corners), names and
// cube coordinates back and forth, whatever order the faces are stored in.
TEST(StackSphere, NeighboursAreSymmetricAcrossEdgesAndCorners) {
    for (const int n : { 4, 16, 80 }) {
        const CubeSphere s(n, 10000);
        for (const std::array<int, 6>& order : { std::array<int, 6>{ 0, 1, 2, 3, 4, 5 }, std::array<int, 6>{ 4, 2, 5, 0, 3, 1 } }) {
            const SphereGraph g(s, order);
            ASSERT_EQ(g.count, (size_t)6 * n * n + 2);
            size_t nodes = 0, corners = 0;
            for (size_t c = 0; c < g.slots; ++c) {
                if (!g.here(c)) { ASSERT_TRUE(g.here(g.real[c])); continue; }
                ++nodes;
                const Cube p = g.cube(c);
                ASSERT_EQ(s.name(p), g.name(c));
                ASSERT_EQ(g.slot(g.name(c)), (int32_t)c);
                std::set<size_t> near; int32_t last = -1;
                g.next(c, [&](size_t o) {
                    ASSERT_TRUE(g.here(o)); ASSERT_NE(o, c);
                    ASSERT_GT(g.name(o), last); last = g.name(o);
                    near.insert(o);
                    bool back = false; g.next(o, [&](size_t b) { back = back || b == c; });
                    ASSERT_TRUE(back) << g.name(c) << " to " << g.name(o);
                    const int64_t d = Length(s.place(p), s.place(g.cube(o)));
                    ASSERT_GT(d, s.cell * 600); ASSERT_LT(d, s.cell * 1700);
                });
                const bool corner = std::abs(p[0]) == n && std::abs(p[1]) == n && std::abs(p[2]) == n;
                corners += corner;
                ASSERT_EQ(near.size(), corner ? 6u : 8u);
                CubeSphere::Link l[8]; const int m = s.around(p, l);
                ASSERT_EQ((size_t)m, near.size());
                for (int k = 0; k < m; ++k) ASSERT_TRUE(near.count(g.slot(l[k].name)));
            }
            ASSERT_EQ(nodes, g.count); ASSERT_EQ(corners, 8u);
        }
    }
}

// One table serves all six faces: the lengths between places are the table's on every face, the same after a quarter turn
// and mirrored, and the areas add up to the planet.
TEST(StackSphere, OneLengthAndAreaTableForAllFaces) {
    const CubeSphere s(80, 10000); const SphereTable t(s);
    const int n = s.n, S = s.side();
    for (int f = 0; f < 6; ++f)
        for (int j = 0; j < S; ++j)
            for (int i = 0; i < S; ++i) {
                const size_t c = (size_t)j * S + i; const Place3 p = s.place(s.cube(f, i, j));
                if (i < n) ASSERT_EQ(t.len[SphereTable::kU][c], Length(p, s.place(s.cube(f, i + 1, j))));
                if (j < n) ASSERT_EQ(t.len[SphereTable::kV][c], Length(p, s.place(s.cube(f, i, j + 1))));
                if (i < n && j < n) ASSERT_EQ(t.len[SphereTable::kUV][c], Length(p, s.place(s.cube(f, i + 1, j + 1))));
                if (i < n) ASSERT_EQ(t.len[SphereTable::kU][c], t.len[SphereTable::kV][(size_t)i * S + j]);
                if (i < n) ASSERT_EQ(t.len[SphereTable::kU][c], t.len[SphereTable::kU][(size_t)j * S + n - 1 - i]);
                ASSERT_EQ(t.area[c], t.area[(size_t)i * S + j]); ASSERT_EQ(t.area[c], t.area[(size_t)j * S + n - i]);
            }
    const SphereGraph g(s); int64_t sum = 0;
    for (size_t c = 0; c < g.slots; ++c) if (g.here(c)) sum += t.area[g.inFace(c)];
    const double whole = 4 * 3.14159265358979 * 10000.0 * 10000.0;
    EXPECT_NEAR(sum / whole, 1.0, 0.001);
    const size_t mid = (size_t)(n / 2) * S + n / 2, edge = (size_t)(n / 2) * S;
    printf("sphere table: cell %d m; middle u %d v %d uv %d area %d; edge middle along %d across %d area %d; corner u %d uv %d vu %d area %d; whole %.6f\n", s.cell, t.len[0][mid], t.len[1][mid], t.len[2][mid], t.area[mid],
           t.len[1][edge], t.len[0][edge], t.area[edge], t.len[0][0], t.len[2][0], t.len[3][0], t.area[0], sum / whole);
}

} // namespace
#endif
