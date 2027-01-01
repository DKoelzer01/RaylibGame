#include "rendezvous.h"
#include <algorithm>
#include <cmath>

namespace {
double Dot(const DVec3& a, const DVec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
}

Rendezvous ComputeRendezvous(DVec3 ourPos, DVec3 ourVel, DVec3 targetPos, DVec3 targetVel) {
    const DVec3 rel = targetPos - ourPos;
    const DVec3 relVel = targetVel - ourVel;
    Rendezvous r;
    r.range = rel.length();
    r.relativeSpeed = relVel.length();
    if (r.range > 1e-9) {
        const DVec3 hat = rel * (1.0 / r.range);
        r.closingSpeed = -(relVel.x * hat.x + relVel.y * hat.y + relVel.z * hat.z);
    }
    const double v2 = Dot(relVel, relVel);
    r.timeToClosest = (v2 > 1e-12) ? std::max(0.0, -Dot(rel, relVel) / v2) : 0.0;
    r.closestApproach = (rel + relVel * r.timeToClosest).length();
    return r;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(Rendezvous, HeadOnApproach) {
    const Rendezvous r = ComputeRendezvous(DVec3(0, 0, 0), DVec3(0, 0, 0), DVec3(0, 0, 100), DVec3(0, 0, -2));
    EXPECT_NEAR(r.range, 100.0, 1e-9);
    EXPECT_NEAR(r.relativeSpeed, 2.0, 1e-9);
    EXPECT_NEAR(r.closingSpeed, 2.0, 1e-9);
    EXPECT_NEAR(r.timeToClosest, 50.0, 1e-9);
    EXPECT_NEAR(r.closestApproach, 0.0, 1e-9);
}

TEST(Rendezvous, Miss) {
    const Rendezvous r = ComputeRendezvous(DVec3(0, 0, 0), DVec3(0, 0, 0), DVec3(100, 0, 0), DVec3(-2, 1, 0));
    EXPECT_NEAR(r.closingSpeed, 2.0, 1e-9);
    EXPECT_NEAR(r.timeToClosest, 40.0, 1e-9);
    EXPECT_NEAR(r.closestApproach, 44.72135954999579, 1e-9);
}

TEST(Rendezvous, Opening) {
    const Rendezvous r = ComputeRendezvous(DVec3(0, 0, 0), DVec3(0, 0, 0), DVec3(0, 0, 100), DVec3(0, 0, 3));
    EXPECT_NEAR(r.closingSpeed, -3.0, 1e-9);
    EXPECT_NEAR(r.timeToClosest, 0.0, 1e-9);
    EXPECT_NEAR(r.closestApproach, 100.0, 1e-9);
}

TEST(Rendezvous, AlreadyClosest) {
    // Closest now: relative velocity has no closing component (dot(rel, relVel) > 0).
    const Rendezvous r = ComputeRendezvous(DVec3(0, 0, 0), DVec3(0, 0, 0), DVec3(100, 0, 0), DVec3(1, 1, 0));
    EXPECT_NEAR(r.timeToClosest, 0.0, 1e-9);
    EXPECT_NEAR(r.closestApproach, 100.0, 1e-9);
    EXPECT_NEAR(r.closingSpeed, -1.0, 1e-9);
}

TEST(Rendezvous, Stationary) {
    const Rendezvous r = ComputeRendezvous(DVec3(0, 0, 0), DVec3(1, 0, 0), DVec3(100, 0, 0), DVec3(1, 0, 0));
    EXPECT_NEAR(r.relativeSpeed, 0.0, 1e-9);
    EXPECT_NEAR(r.closingSpeed, 0.0, 1e-9);
    EXPECT_NEAR(r.timeToClosest, 0.0, 1e-9);
    EXPECT_NEAR(r.closestApproach, 100.0, 1e-9);
}
#endif
