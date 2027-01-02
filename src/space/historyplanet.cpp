#include "historyplanet.h"

#include "voxel.h"

#include <cmath>

RegionSample PlanetFieldRegionSample(Vector3 unitDir, const void* ctx) {
    const PlanetField& pf = *static_cast<const PlanetField*>(ctx);
    const float e = pf.elevation(unitDir); // heightM, metres above sea level
    // Wet test, copied from Wet() in structures.cpp: sea, or inland water at the surface there.
    bool wet = e < 1.0f;
    if (!wet) {
        wet = pf.inlandWaterNear(unitDir, 0.0f) && pf.waterElevation(unitDir) != PlanetField::kNoWater &&
              pf.waterElevation(unitDir) > e - 0.5f;
    }
    const int b = (int)pf.biomeAt(unitDir, e); // Biome is enum class, Ocean = 0
    const bool ocean = wet || b == 0;
    RegionSample s;
    s.heightM = e;
    s.ocean = ocean;
    s.biome = ocean ? 0 : b; // a land sample never has biome 0 and every ocean sample has it
    s.riverSize = 0; // PlanetField has no public river-size query
    return s;
}

void BuildHistoryRegionsForPlanet(HistoryDb& db, const PlanetField& field) {
    BuildHistoryRegions(db, field.radius, PlanetFieldRegionSample, &field);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(HistoryPlanet, LandNeverBiomeZeroAndOceanAlwaysHasIt) {
    PlanetField pf(42u, 12000.0f, false);
    int land = 0, ocean = 0;
    for (int i = 0; i < 512; ++i) {
        const float y = 1.0f - 2.0f * ((float)i + 0.5f) / 512.0f;
        const float r = std::sqrt(std::max(0.0f, 1.0f - y * y));
        const float angle = 2.39996323f * (float)i;
        const Vector3 dir{r * std::cos(angle), y, r * std::sin(angle)};
        const RegionSample s = PlanetFieldRegionSample(dir, &pf);
        if (s.ocean) { ++ocean; EXPECT_EQ(s.biome, 0); }
        else { ++land; EXPECT_NE(s.biome, 0); }
    }
    EXPECT_GT(land, 0);
    EXPECT_GT(ocean, 0);
}

TEST(HistoryPlanet, BuiltDbHasLandRegionAndIsDeterministic) {
    PlanetField pfA(42u, 12000.0f, false);
    PlanetField pfB(42u, 12000.0f, false);
    HistoryDb a, b;
    BuildHistoryRegionsForPlanet(a, pfA);
    BuildHistoryRegionsForPlanet(b, pfB);
    EXPECT_GT(a.RegionCount(), 0u);
    EXPECT_EQ(a.ContentHash(), b.ContentHash());
    bool hasLand = false;
    for (uint32_t i = 0; i < a.RegionCount(); ++i) {
        const HistoryRegion* r = a.Region(i);
        if (r && r->biome != 0) hasLand = true;
    }
    EXPECT_TRUE(hasLand);
}
#endif // RAYLIBGAME_UNIT_TESTS
