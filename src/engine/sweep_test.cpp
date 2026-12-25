#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstring>
#include "sweep.h"

namespace {

// (#2516) A talus-like in-place pass on a grid with a few long-range and one-way links (the cube's face edges).
TEST(OrderedSweep, SameBitsAsTheSerialLoopOnAnyThreadCount) {
    const size_t W = 97, n = W * 83;
    auto touched = [&](size_t c, auto&& visit) {
        const size_t x = c % W, y = c / W;
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx) {
                if ((!dx && !dy) || (x == 0 && dx < 0) || (x == W - 1 && dx > 0)) continue;
                const long long o = ((long long)y + dy) * (long long)W + (long long)x + dx;
                if (o >= 0 && o < (long long)n) visit((size_t)o);
            }
        if (x == 0 || x == W - 1) visit((c * 7919) % n); // far, and not mirrored
    };
    auto run = [&](int threads, size_t segment) {
        std::vector<float> h(n);
        for (size_t c = 0; c < n; ++c) h[c] = (float)((c * 2654435761u) % 1000);
        const OrderedSweep sweep(n, W, segment, touched);
        for (int step = 0; step < 4; ++step)
            sweep.run(threads, [&](size_t c) {
                touched(c, [&](size_t o) {
                    const float excess = h[c] - h[o] - 3.0f;
                    if (excess > 0.0f) { h[c] -= 0.37f * excess; h[o] += 0.37f * excess; }
                });
            });
        return h;
    };
    const std::vector<float> serial = run(1, 16);
    for (int threads : { 2, 5, 16 })
        for (size_t segment : { 1, 16, 1000 }) {
            const std::vector<float> got = run(threads, segment);
            EXPECT_EQ(memcmp(got.data(), serial.data(), n * sizeof(float)), 0) << threads << " threads, segment " << segment;
        }
}

} // namespace
#endif
