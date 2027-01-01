#include "rendezvous.h"
#include "station.h"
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

Rendezvous ComputeRendezvousOrbit(double mu, DVec3 ourRel, DVec3 ourVelRel, DVec3 targetRel, DVec3 targetVelRel) {
    // Instantaneous values are the same as the straight-line readout.
    Rendezvous r = ComputeRendezvous(ourRel, ourVelRel, targetRel, targetVelRel);
    r.closestApproach = 0.0;
    r.timeToClosest = 0.0;
    r.propagated = false;
    KeplerOrbit ship, target;
    if (!Kepler_Elements(mu, ourRel, ourVelRel, 0.0, ship) || !Kepler_Elements(mu, targetRel, targetVelRel, 0.0, target))
        return r; // unbound: no propagated closest approach
    const double window = std::min(2.0 * M_PI / ship.n, 3600.0); // s: one ship orbit, capped
    const int intervals = 180;
    auto distanceAt = [&](double t) {
        DVec3 rs, vs, rt, vt;
        Kepler_State(ship, t, rs, vs);
        Kepler_State(target, t, rt, vt);
        return (rt - rs).length();
    };
    int best = 0;
    double bestDist = distanceAt(0.0);
    for (int i = 1; i <= intervals; ++i) {
        const double d = distanceAt(window * i / intervals);
        if (d < bestDist - 1e-6) { bestDist = d; best = i; } // m: ignore roundoff ties at t=0
    }
    if (best == 0) {
        r.closestApproach = r.range;
        r.timeToClosest = 0.0;
    } else {
        double lo = std::max(0.0, window * (best - 1) / intervals);
        double hi = std::min(window, window * (best + 1) / intervals);
        // Golden-section refine the bracket around the best sample.
        const double invPhi = (std::sqrt(5.0) - 1.0) / 2.0;
        double c = hi - invPhi * (hi - lo);
        double d = lo + invPhi * (hi - lo);
        double fc = distanceAt(c), fd = distanceAt(d);
        for (int k = 0; k < 40; ++k) {
            if (fc < fd) { hi = d; d = c; fd = fc; c = hi - invPhi * (hi - lo); fc = distanceAt(c); }
            else { lo = c; c = d; fc = fd; d = lo + invPhi * (hi - lo); fd = distanceAt(d); }
        }
        const double t = 0.5 * (lo + hi);
        r.closestApproach = distanceAt(t);
        r.timeToClosest = t;
    }
    r.propagated = true;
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
TEST(RendezvousOrbit, SameCircularOrbitPhaseGap) {
    const double mu = 1e6;
    const double ang = 0.3;
    const DVec3 ship(10000, 0, 0), shipVel(0, 10, 0);
    const DVec3 target(10000 * std::cos(ang), 10000 * std::sin(ang), 0);
    const DVec3 targetVel(10 * -std::sin(ang), 10 * std::cos(ang), 0);
    const Rendezvous r = ComputeRendezvousOrbit(mu, ship, shipVel, target, targetVel);
    EXPECT_TRUE(r.propagated);
    EXPECT_NEAR(r.range, 2 * 10000 * std::sin(0.15), 1.0);
    EXPECT_NEAR(r.closestApproach, 2 * 10000 * std::sin(0.15), 1.0);
    EXPECT_NEAR(r.timeToClosest, 0.0, 1e-9);
}

TEST(RendezvousOrbit, SlightlyLowerOrbitCloses) {
    const double mu = 1e6;
    const double ang = -0.05, speed = std::sqrt(1e6 / 9900.0);
    const DVec3 ship(10000, 0, 0), shipVel(0, 10, 0);
    const DVec3 target(9900 * std::cos(ang), 9900 * std::sin(ang), 0);
    const DVec3 targetVel(speed * -std::sin(ang), speed * std::cos(ang), 0);
    const Rendezvous r = ComputeRendezvousOrbit(mu, ship, shipVel, target, targetVel);
    EXPECT_TRUE(r.propagated);
    EXPECT_LT(r.closestApproach, 100.0);
    EXPECT_GT(r.timeToClosest, 0.0);
}

TEST(RendezvousOrbit, Opening) {
    const double mu = 1e6;
    const double speed = std::sqrt(1e6 / 11000.0);
    const DVec3 ship(10000, 0, 0), shipVel(0, 10, 0);
    const DVec3 target(11000, 0, 0), targetVel(0, speed, 0);
    const Rendezvous r = ComputeRendezvousOrbit(mu, ship, shipVel, target, targetVel);
    EXPECT_TRUE(r.propagated);
    EXPECT_NEAR(r.closestApproach, 1000.0, 1.0);
    EXPECT_NEAR(r.timeToClosest, 0.0, 1e-9);
}

TEST(RendezvousOrbit, EscapeShowsInstantaneousOnly) {
    const double mu = 1e6;
    const Rendezvous r = ComputeRendezvousOrbit(mu, DVec3(10000, 0, 0), DVec3(0, 15, 0), DVec3(10000, 1000, 0), DVec3(0, 10, 0));
    EXPECT_FALSE(r.propagated);
    EXPECT_NEAR(r.closestApproach, 0.0, 1e-9);
    EXPECT_NEAR(r.timeToClosest, 0.0, 1e-9);
    EXPECT_NEAR(r.range, 1000.0, 1e-9);
    EXPECT_NEAR(r.relativeSpeed, 5.0, 1e-9);
}
#endif
