#ifdef RAYLIBGAME_UNIT_TESTS
#include "s0surface.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>

// (#6196) The speeds water.fs blends to at the box's edge.
TEST(S0Edge, EdgeSpeedsSkipTheSlowedColumnsAtTheEdge) {
    s0snap::Snapshot s;
    s.nx = s.ny = 64;
    s.col.resize(64 * 64);
    for (int j = 24; j < 34; ++j)
        for (int i = 0; i < 64; ++i) { // a river west to east, slow in the four columns at each end
            s0snap::Column& c = s.col[(size_t)j * 64 + i];
            c.depthM = 1.0f;
            c.velX = i < 4 || i >= 60 ? 0.5f : 2.0f;
        }
    const std::vector<float> e = s0surface::EdgeSpeeds(s);
    const auto at = [&](int side, int p) { return e[(size_t)side * s0surface::kMaxColumns + p]; };
    EXPECT_FLOAT_EQ(at(0, 29), 2.0f);  // west
    EXPECT_FLOAT_EQ(at(1, 29), 2.0f);  // east
    EXPECT_FLOAT_EQ(at(4, 29), 1.0f);
    EXPECT_FLOAT_EQ(at(6, 10), 0.0f); // south: no water near that side
}

TEST(S0Edge, AnObliqueRiverKeepsItsSpeedBesideTheSampledColumns) {
    s0snap::Snapshot s;
    s.nx = s.ny = 128;
    s.col.resize(128 * 128);
    for (int j = 0; j < 128; ++j)
        for (int i = 0; i < 128; ++i) // 12 m wide, at 45 degrees, over the west side at j = 40
            if (std::abs(j - i - 40) <= 8) {
                s0snap::Column& c = s.col[(size_t)j * 128 + i];
                c.depthM = 1.0f;
                c.velX = c.velY = 1.41421356f;
            }
    const std::vector<float> e = s0surface::EdgeSpeeds(s);
    const auto at = [&](int row, int p) { return e[(size_t)row * s0surface::kMaxColumns + p]; };
    for (int out = 0; out <= 30; ++out) // where the river runs outside the west side, this far out
        for (int p = std::max(0, 40 - out - 8); p <= 40 - out + 8; ++p) {
            EXPECT_NEAR(at(0, p), 2.0f, 1e-4f) << out << " " << p;
            EXPECT_GT(at(4, p), 0.8f) << out << " " << p;
        }
    for (int p = 1; p < 128; ++p) EXPECT_LT(std::fabs(at(4, p) - at(4, p - 1)), 0.05f) << p; // no step along the side
}
#endif
