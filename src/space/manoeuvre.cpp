#include "manoeuvre.h"
#include <cmath>

namespace {
    double Dot(const DVec3& a, const DVec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
    DVec3 Cross(const DVec3& a, const DVec3& b) { return DVec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
    constexpr double kPi = 3.14159265358979323846;
}

// OrbitElements constructor: compute orbital elements from state vector (r, v) around mu.
// Same formulas as DrawOrbitMap in rocket.cpp lines 1041-1051.
OrbitElements::OrbitElements(double mu, const DVec3& r, const DVec3& v) : mu(mu), r(r), v(v) {
    DVec3 h = Cross(r, v);
    const double hl = h.length(), rl = r.length();
    DVec3 ev = Cross(v, h) * (1.0 / mu) - r * (1.0 / rl);
    e = ev.length();
    P = e > 1e-6 ? ev * (1.0 / e) : r * (1.0 / rl);
    DVec3 n = hl < 1e-6 ? (Cross(r, DVec3(0, 1, 0)).length() > 1e-6 ? Cross(r, DVec3(0, 1, 0)) : DVec3(1, 0, 0)) : h;
    Q = Cross(n * (1.0 / n.length()), P);
    semiLatus = hl * hl / mu;
    rp = semiLatus / (1.0 + e);
    ra = e < 1.0 ? semiLatus / (1.0 - e) : -1.0;
}
// PredictedConic: orbit after an instantaneous prograde/retrograde burn along the current velocity direction.
OrbitElements PredictedConic(const OrbitElements& el, double dvPrograde) {
    const double vl = el.v.length();
    if (vl < 1e-9) return el;
    return OrbitElements(el.mu, el.r, el.v * ((vl + dvPrograde) / vl));
}
// HohmannTransfer: semi-major axis, time of flight, and angles for a Hohmann-style transfer between circular radii.
HohmannResult HohmannTransfer(double mu, double r1, double r2) {
    if (mu <= 0.0 || r1 <= 0.0 || r2 <= 0.0) return {};
    HohmannResult h;
    h.a = (r1 + r2) / 2.0;
    h.tof = kPi * std::sqrt(h.a * h.a * h.a / mu);
    h.departureAngle = r2 >= r1 ? 0.0 : kPi;
    h.arrivalAngle = h.departureAngle + kPi;
    return h;
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(Manoeuvre, ProgradeBurnRaisesApoapsis) {
    const double mu = 3.986e14, r = 6871e3; // circular, 500 km altitude, Earth-like mu
    const OrbitElements el(mu, DVec3(r, 0, 0), DVec3(0, sqrt(mu / r), 0));
    EXPECT_NEAR(el.e, 0.0, 1e-9);
    EXPECT_NEAR(el.rp, r, 1.0);
    EXPECT_NEAR(el.ra, r, 1.0);
    const OrbitElements p = PredictedConic(el, 100.0);
    EXPECT_GT(p.ra, el.ra + 1000.0);
    EXPECT_NEAR(p.rp, r, 1.0); // the burn point stays the periapsis
}

TEST(Manoeuvre, RetrogradeLowersPeriapsis) {
    const double mu = 3.986e14, r = 6871e3;
    const OrbitElements el(mu, DVec3(r, 0, 0), DVec3(0, sqrt(mu / r), 0));
    const OrbitElements p = PredictedConic(el, -100.0);
    EXPECT_LT(p.rp, el.rp - 1000.0);
    EXPECT_NEAR(p.ra, r, 1.0); // the burn point stays the apoapsis
}

TEST(Manoeuvre, ZeroBurnMatchesCurrentOrbit) {
    const double mu = 3.986e14, r = 6871e3;
    const OrbitElements el(mu, DVec3(r, 0, 0), DVec3(0, sqrt(mu / r), 0));
    const OrbitElements p = PredictedConic(el, 0.0);
    EXPECT_EQ(p.e, el.e);
    EXPECT_EQ(p.semiLatus, el.semiLatus);
    EXPECT_EQ(p.ra, el.ra);
    EXPECT_EQ(p.rp, el.rp);
}

TEST(Manoeuvre, HohmannTimeOfFlight) {
    const double mu = 3.986e14, r1 = 6871e3, r2 = 42164e3;
    const HohmannResult h = HohmannTransfer(mu, r1, r2);
    EXPECT_NEAR(h.a, (r1 + r2) / 2.0, 1e-9);
    EXPECT_NEAR(h.tof, kPi * sqrt(pow((r1 + r2) / 2.0, 3.0) / mu), h.tof * 1e-9);
    EXPECT_NEAR(h.departureAngle, 0.0, 1e-12);
    EXPECT_NEAR(h.arrivalAngle, kPi, 1e-12);
}
#endif
