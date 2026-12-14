#include "bossphases.h"

#include <cmath>
#include <algorithm>

static inline uint32_t Rng(uint32_t& s) { s = s * 1664525u + 1013904223u; return s; }
static inline float Rand01(uint32_t& s) { return (float)(Rng(s) >> 8) * (1.0f / 16777216.0f); }

namespace bossphases {

std::vector<int> ShuffleOrder(const std::vector<int>& phases, uint32_t seed) {
    std::vector<int> out(phases);
    if ((int)out.size() > kMaxPhases) out.resize(kMaxPhases);
    int n = (int)out.size();
    if (n == 0) return out;

    uint32_t s = seed;
    for (int attempt = 0; attempt < kShuffleTries; ++attempt) {
        // Fisher-Yates from the end
        for (int i = n - 1; i >= 1; --i) {
            int j = (int)(Rand01(s) * (float)(i + 1));
            if (j > i) j = i;
            std::swap(out[i], out[j]);
        }
        // Check no two equal phases are side by side
        bool clean = true;
        for (int i = 1; i < n; ++i) {
            if (out[i] == out[i - 1]) { clean = false; break; }
        }
        if (clean) return out;
    }
    return out;
}

std::vector<double> PhaseTimes(const std::vector<int>& order, uint32_t seed) {
    int n = (int)order.size();
    std::vector<double> times;
    times.reserve(n);
    uint32_t s = seed;
    for (int i = 0; i < n; ++i) {
        float u = Rand01(s);
        double t = (double)i * kMinGap + ((double)(2.0f * u) - 1.0) * kJitterBound;
        times.push_back(t);
    }
    return times;
}

}  // namespace bossphases

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
using namespace bossphases;

TEST(BossPhases, ShuffleIsAPermutation) {
    std::vector<int> in = {0, 1, 2, 3, 4, 1, 0};
    for (uint32_t seed = 1; seed <= 20; ++seed) {
        auto out = ShuffleOrder(in, seed);
        ASSERT_EQ((int)out.size(), 7);
        auto a = in;
        auto b = out;
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        EXPECT_EQ(a, b);
    }
}

TEST(BossPhases, ShuffleVariesWithSeed) {
    std::vector<int> in = {0, 1, 2, 3};
    auto a = ShuffleOrder(in, 42);
    auto b = ShuffleOrder(in, 42);
    EXPECT_EQ(a, b);

    std::vector<std::vector<int>> orders;
    for (uint32_t seed = 1; seed <= 30; ++seed) {
        auto o = ShuffleOrder(in, seed);
        bool found = false;
        for (auto& existing : orders) {
            if (existing == o) { found = true; break; }
        }
        if (!found) orders.push_back(o);
    }
    EXPECT_GE((int)orders.size(), 2);
}

TEST(BossPhases, ShuffleNoAdjacentDuplicateWhenPossible) {
    std::vector<int> in = {2, 2, 3, 3, 4};
    for (uint32_t seed = 1; seed <= 10; ++seed) {
        auto out = ShuffleOrder(in, seed);
        for (int i = 1; i < (int)out.size(); ++i) {
            EXPECT_NE(out[i], out[i - 1]) << "seed " << seed << " i " << i;
        }
    }
}

TEST(BossPhases, PhaseTimesWithinGapBounds) {
    std::vector<int> order = {0, 1, 2, 3, 4, 5};
    auto t = PhaseTimes(order, 7);
    ASSERT_EQ((int)t.size(), 6);
    // t[0] within +-kJitterBound of 0
    EXPECT_NEAR(t[0], 0.0, kJitterBound + 1e-9);
    for (int i = 1; i < 6; ++i) {
        double gap = t[i] - t[i - 1];
        double lo = kMinGap - 2.0 * kJitterBound - 1e-9;
        double hi = kMinGap + 2.0 * kJitterBound + 1e-9;
        EXPECT_GE(gap, lo);
        EXPECT_LE(gap, hi);
    }
}

#endif
