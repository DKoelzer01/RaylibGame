// Tests for the ring band day-air veil (#6614): BandAirVeil is the star rule
// (atmosphere.fs: hidden by density * day), with scene.cpp's atmDensity and day formulas.
// The shader only applies airVeil, so these numbers decide whether the band fades.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cmath>
#include <fstream>
#include <string>
#include "ring.h"

TEST(RingBand, AirVeilGroundNoonIsFull) {
    EXPECT_FLOAT_EQ(BandAirVeil(0.0f, 25000.0f, 1.0f), 1.0f);
}

TEST(RingBand, AirVeilSunBelowHorizonIsZero) {
    EXPECT_FLOAT_EQ(BandAirVeil(0.0f, 25000.0f, -0.2f), 0.0f);
}

TEST(RingBand, AirVeilAboveTheAirIsZero) {
    EXPECT_FLOAT_EQ(BandAirVeil(25000.0f, 25000.0f, 1.0f), 0.0f);
    EXPECT_FLOAT_EQ(BandAirVeil(100000.0f, 25000.0f, 1.0f), 0.0f);
}

TEST(RingBand, AirVeilFallsWithAltitude) {
    const float top = BandAirVeil(0.0f, 25000.0f, 1.0f);
    const float mid = BandAirVeil(12500.0f, 25000.0f, 1.0f);
    EXPECT_LT(mid, top);
    EXPECT_GT(mid, 0.0f);
    EXPECT_FLOAT_EQ(mid, std::pow(0.5f, 1.5f));
}

TEST(RingBand, AirVeilOffWithoutAir) {
    EXPECT_FLOAT_EQ(BandAirVeil(0.0f, 0.0f, 1.0f), 0.0f);
}

TEST(RingBand, ShaderAppliesOnlyAirVeil) {
    std::ifstream f("resources/ring_band.fs");
    const std::string fs((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    EXPECT_FALSE(fs.empty()) << "resources/ring_band.fs not readable from the repo root";
    EXPECT_NE(fs.find("uniform float airVeil"), std::string::npos);
    EXPECT_NE(fs.find("alpha *= 1.0 - 0.9 * airVeil"), std::string::npos);
    EXPECT_EQ(fs.find("smoothstep(0.008"), std::string::npos) << "the ambient-luminance fade is out";
    EXPECT_EQ(fs.find("bandVariant"), std::string::npos) << "no variant switch remains";
}

#endif
