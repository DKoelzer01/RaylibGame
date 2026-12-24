// (#4843) Unit tests of manadrift.h.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include "manadrift.h"

// (#4843) A CPU copy of parts.fs's noise (h21 / vn / fbmDrift) and the mana field's band, to check that the pattern does not
// jump when the clock or a wrapped scroll goes round.
namespace {
double Mod(double x, double m) { return x - m * std::floor(x / m); }
double H21(double x, double y) {
    const uint32_t cx = (uint32_t)Mod(x + 0.5, 289.0), cy = (uint32_t)Mod(y + 0.5, 289.0);
    uint32_t h = cx * 73856093u ^ cy * 19349663u;
    h = (h ^ (h >> 13)) * 1274126177u;
    return ((h ^ (h >> 16)) >> 8) / 16777216.0;
}
double Vn(double x, double y) {
    const double ix = std::floor(x), iy = std::floor(y);
    double fx = x - ix, fy = y - iy;
    fx = fx * fx * (3 - 2 * fx); fy = fy * fy * (3 - 2 * fy);
    const double a = H21(ix, iy) + (H21(ix + 1, iy) - H21(ix, iy)) * fx;
    const double b = H21(ix, iy + 1) + (H21(ix + 1, iy + 1) - H21(ix, iy + 1)) * fx;
    return a + (b - a) * fy;
}
template <class S> double Fbm(double x, double y, const S& s) {
    return 0.5 * Vn(x, y - s[0]) + 0.3 * Vn(x * 2.13 + 7.1, y * 2.13 + 7.1 - s[1]) + 0.2 * Vn(x * 4.37 + 3.3, y * 4.37 + 3.3 - s[2]);
}
double Band(const ManaDrift& d, int i) {
    const double x = 0.37 * i - 3.0, y = 0.23 * i - 2.0, z = 0.11 * i;
    const double n = 2.0 * Fbm((z - x) * 0.5, y * 0.5, d.inner);
    return Fbm((x + z) * 1.5 + n, y * 1.5 + n, d.outer);
}
template <class F> double Jump(double t, F drift) {
    constexpr double eps = 1e-4; // s
    double worst = 0;
    for (int i = 0; i < 32; ++i) worst = std::max(worst, std::fabs(Band(drift(t + eps), i) - Band(drift(t - eps), i)));
    return worst;
}
double Jump(double t) { return Jump(t, ManaDriftAt); }
}

// (#6038) Fixed values. The test pins the CPU copy of the hash, which must be kept in step with h21 in resources/parts.fs by hand.
TEST(ManaDrift, NoiseHashIsFixedAndRepeatsEvery289Cells) {
    EXPECT_EQ(H21(1, 0), 6523926 / 16777216.0);
    EXPECT_EQ(H21(17, 42), 8950660 / 16777216.0);
    EXPECT_EQ(H21(-1, -1), H21(288, 288));
    EXPECT_EQ(H21(17 + 289, 42 - 289), H21(17, 42));
}

// The wraps are found in ManaDriftAt itself (a scroll that goes down), so a wrap at a wrong length is checked too.
TEST(ManaDrift, ContinuousAcrossTheHourAndEveryScrollWrap) {
    for (double hour : { 3600.0, 7200.0, 360000.0 }) EXPECT_LT(Jump(hour), 0.01) << "t = " << hour;
    auto scrolls = [](double t) {
        const ManaDrift d = ManaDriftAt(t);
        return std::array<float, 6>{ d.inner[0], d.inner[1], d.inner[2], d.outer[0], d.outer[1], d.outer[2] };
    };
    std::array<int, 6> wraps{};
    for (int s = 0; s < 3600; ++s) { // s; the longest wrap is 289 / 0.175 = 1651 s
        const auto before = scrolls(s), after = scrolls(s + 1);
        for (int k = 0; k < 6; ++k) {
            if (after[k] >= before[k]) continue;
            double lo = s, hi = s + 1;
            for (int i = 0; i < 30; ++i) {
                const double mid = 0.5 * (lo + hi);
                (scrolls(mid)[k] < before[k] ? hi : lo) = mid;
            }
            EXPECT_LT(Jump(hi), 0.01) << "scroll " << k << " wraps at t = " << hi;
            ++wraps[k];
        }
    }
    for (int k = 0; k < 6; ++k) EXPECT_GE(wraps[k], 2) << "scroll " << k;
}

// The control: the clock wrapped at an hour before it is scaled (the code before #4843) does jump, so the check above sees it.
TEST(ManaDrift, TheHourlyClockWrapJumped) {
    EXPECT_GT(Jump(3600.0, [](double t) { return ManaDriftAt(std::fmod(t, 3600.0)); }), 0.05);
}

TEST(ManaDrift, ScrollsAtTheFieldsSpeed) {
    const ManaDrift d = ManaDriftAt(10.0);
    EXPECT_NEAR(d.inner[0], 1.75f, 1e-4f);
    EXPECT_NEAR(d.outer[0], 5.25f, 1e-4f);
    EXPECT_NEAR(d.outer[2], 5.25f * 4.37f, 1e-3f);
}
#endif
