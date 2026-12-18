// #3678 slice 1: the province field is Strata_RockProvince (strata.h); this file carries its remaining unit tests (seed sensitivity, region sizes) until the wiring slices make rockfield a module.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include "strata.h"
#include <algorithm>
#include <cmath>

namespace {
// The same Fibonacci sphere as the existing province-field test in strata.cpp.
Vector3 SphereDir(int i, int n) {
    const float y = 1.0f - 2.0f * (i + 0.5f) / n;
    const float r = std::sqrt(std::max(0.0f, 1.0f - y * y));
    const float a = 2.39996323f * i;
    return { r * std::cos(a), y, r * std::sin(a) };
}
} // namespace

TEST(RockField, SeedChangesProvince) {
    int count = 0;
    for (int i = 0; i < 4000; ++i) {
        const Vector3 dir = SphereDir(i, 4000);
        if (Strata_RockProvince(dir, 42u) != Strata_RockProvince(dir, 137u)) ++count;
    }
    EXPECT_GT(count, 400) << "seeds 42 and 137 give the same field: the seed is not mixed into the province noise";
    EXPECT_EQ(Strata_RockProvince(SphereDir(0, 4000), 42u), Strata_RockProvince(SphereDir(0, 4000), 42u)) << "same seed, same field across calls";
}

TEST(RockField, ProvinceRegionSizes) {
    const int n = 4000;
    const unsigned int seed = 42u;
    int counts[4] = {};
    for (int i = 0; i < n; ++i) {
        const Vector3 dir = SphereDir(i, n);
        const uint8_t p = Strata_RockProvince(dir, seed);
        EXPECT_LE(p, 3) << "province id outside the table's range";
        ++counts[p];
    }
    for (int k = 0; k < 4; ++k) {
        EXPECT_GT(counts[k], 0) << "province " << k << " never appears in 4000 directions: not a province field";
    }
    EXPECT_LT(std::max(counts[0], std::max(counts[1], std::max(counts[2], counts[3]))), 3400) << "one province covers more than 85% of the planet: these must be regions";
}
#endif
