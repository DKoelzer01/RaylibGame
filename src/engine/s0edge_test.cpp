#ifdef RAYLIBGAME_UNIT_TESTS
#include "s0surface.h"
#include <gtest/gtest.h>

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
    EXPECT_FLOAT_EQ(at(0, 5), -1.0f);  // dry
    EXPECT_FLOAT_EQ(at(2, 10), -1.0f); // south: no water near that side
}
#endif
