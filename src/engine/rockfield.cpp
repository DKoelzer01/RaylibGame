// #3678 slice 1: the province field is Strata_RockProvince (strata.h); this file carries its remaining unit tests (seed sensitivity, region sizes) until the wiring slices make rockfield a module.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include "strata.h"
#include "voxel.h"
#include "oreveins.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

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
TEST(RockField, DepositHostFollowsProvince) {
    // (#3678 slice 2) The family hosts the province rock at the centre.
    PlanetField f(42u, 32000.0f, false);
    const unsigned int seed = f.terrainSeed();
    const int n = 4000;
    int checked = 0;
    for (int i = 0; i < n; ++i) {
        const Vector3 dir = SphereDir(i, n);
        const float surf = f.radius + f.elevation(dir);
        for (float depth = 50.0f; depth <= 400.0f; depth += 50.0f) { // mantle ~480 m down
            const Vector3 q = Vector3Scale(dir, surf - depth);
            const VeinDeposit d = f.depositOf((int)floorf(q.x / kVeinCell), (int)floorf(q.y / kVeinCell), (int)floorf(q.z / kVeinCell));
            if (!d.exists || d.family < 0) continue;
            const float cd = Vector3Length(d.centre);
            const Vector3 cdir = Vector3Scale(d.centre, 1.0f / cd);
            const uint8_t prov = Strata_RockProvince(cdir, seed, f.radius + f.elevation(cdir) - cd);
            if (prov == 0) continue; // province 0: bed rock
            const char* rock = prov == 1 ? "granite" : prov == 2 ? "basalt" : "limestone";
            const auto& fams = OreFamilies_All();
            ASSERT_LT(d.family, (int)fams.size());
            EXPECT_TRUE(OreFamilies_Hosts(fams[d.family], rock))
                << "province " << (int)prov << ": family " << fams[d.family].id << " does not host " << rock;
            ++checked;
        }
    }
    EXPECT_GT(checked, 50) << "too few checked";
}

// #3678: the strata column (province, hard share, offset, thickness) on seed 42 against one golden, so a change to the rock
// under a place is a deliberate one (ErosionParamsKey does not hash strata code). Directions are integer points on the
// surface of a cube, normalised (no libm in choosing them); offset and thickness are hashed in whole centimetres.
TEST(RockField, ColumnMatchesOneGoldenOnEveryPlatform) {
    PlanetField f(42u, 32000.0f, false);
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](int32_t v) { for (int b = 0; b < 4; ++b) h = (h ^ (((uint32_t)v >> (8 * b)) & 0xFF)) * 1099511628211ull; };
    int seen[4] = {};
    constexpr int N = 6;
    for (int x = -N; x <= N; ++x)
        for (int y = -N; y <= N; ++y)
            for (int z = -N; z <= N; ++z) {
                if (std::max({ std::abs(x), std::abs(y), std::abs(z) }) != N) continue;
                const StrataColumn c = f.strataColumn(Vector3Normalize({ (float)x, (float)y, (float)z }));
                ASSERT_LE(c.province, 3);
                ++seen[c.province];
                mix(c.province);
                mix(c.hardShare);
                mix((int32_t)std::lround(c.offset * 100.0f));
                mix((int32_t)std::lround(c.thick * 100.0f));
            }
    printf("column probe hash %016llx, provinces %d %d %d %d\n", (unsigned long long)h, seen[0], seen[1], seen[2], seen[3]);
    for (int k = 0; k < 4; ++k) EXPECT_GT(seen[k], 0) << "province " << k << " is not in the sample: the golden does not cover it";
    constexpr uint64_t kGolden = 0xaba9d2103ea87801ull; // Linux GCC (sandbox)
    EXPECT_EQ(h, kGolden) << "(#3678) one CI leg only: the platforms' strata column differs; both: a deliberate strata change, "
                             "update the constant (and take a new kErosionBakeVersion)";
}
#endif
