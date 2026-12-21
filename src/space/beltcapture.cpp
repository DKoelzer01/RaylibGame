#include "beltcapture.h"

#include <cmath>

namespace BeltCapture {

bool CanCapture(double range, double relSpeed) {
    return range <= kRange && relSpeed <= kMaxRelSpeed;
}

double CircularSpeed(double mu, double r) {
    return (mu > 0.0 && r > 0.0) ? std::sqrt(mu / r) : 0.0;
}

DVec3 AnchorVelocity(double mu, const DVec3& rel) {
    if (mu <= 0.0 || rel.length() <= 0.0) return { 0.0, 0.0, 0.0 };
    const double tl = std::sqrt(rel.x * rel.x + rel.z * rel.z);
    if (tl <= 0.0) return { 0.0, 0.0, 0.0 };
    return DVec3(-rel.z, 0.0, rel.x) * (CircularSpeed(mu, rel.length()) / tl);
}

}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(BeltCapture, VelocityMatchAndRanges) {
    EXPECT_TRUE(BeltCapture::CanCapture(0.0, 0.0));
    EXPECT_TRUE(BeltCapture::CanCapture(BeltCapture::kRange, BeltCapture::kMaxRelSpeed)) << "bounds inclusive";
    EXPECT_FALSE(BeltCapture::CanCapture(BeltCapture::kRange + 0.1, 0.0));
    EXPECT_FALSE(BeltCapture::CanCapture(0.0, BeltCapture::kMaxRelSpeed + 0.01));
}

TEST(BeltCapture, AnchorCircularises) {
    const double mu = 3.986e14;
    const DVec3 rel = DVec3(2.0e6, 0.0, 0.0);
    const DVec3 v = BeltCapture::AnchorVelocity(mu, rel);
    EXPECT_NEAR(v.length(), std::sqrt(mu / 2.0e6), 1e-6);
    EXPECT_NEAR(v.x, 0.0, 1e-9);
    EXPECT_NEAR(v.y, 0.0, 1e-9);
    EXPECT_GT(v.z, 0.0) << "prograde +z";
    EXPECT_EQ(BeltCapture::CircularSpeed(mu, 0.0), 0.0);
    EXPECT_EQ(BeltCapture::CircularSpeed(0.0, 2.0e6), 0.0);
}
#endif
