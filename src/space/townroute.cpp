#include "townroute.h"

#include "../engine/detmath.h"

#include <cmath>

namespace {
// Angle between two unit directions, or -1.0 when degenerate (coincident or antipodal).
double RouteAngle(const Vector3& a, const Vector3& b) {
    const double dot = (double)a.x * (double)b.x + (double)a.y * (double)b.y + (double)a.z * (double)b.z;
    if (dot >= 1.0 - 1e-7 || dot <= -1.0 + 1e-7) return -1.0;
    const double cx = (double)a.y * (double)b.z - (double)a.z * (double)b.y;
    const double cy = (double)a.z * (double)b.x - (double)a.x * (double)b.z;
    const double cz = (double)a.x * (double)b.y - (double)a.y * (double)b.x;
    double crossLen = std::sqrt(cx * cx + cy * cy + cz * cz);
    if (crossLen > 1.0) crossLen = 1.0;
    double angle = det::Asin(crossLen);
    if (dot < 0.0) angle = 3.14159265358979323846 - angle;
    return angle;
}

// Spherical interpolation between two unit directions at angle, in double.
Vector3 RouteSlerp(Vector3 from, Vector3 to, double t, double angle) {
    const double sFrom = det::Sin((1.0 - t) * angle);
    const double sTo = det::Sin(t * angle);
    const double denom = det::Sin(angle);
    double x = (sFrom * (double)from.x + sTo * (double)to.x) / denom;
    double y = (sFrom * (double)from.y + sTo * (double)to.y) / denom;
    double z = (sFrom * (double)from.z + sTo * (double)to.z) / denom;
    const double len = std::sqrt(x * x + y * y + z * z);
    if (len > 0.0) { x /= len; y /= len; z /= len; }
    return { (float)x, (float)y, (float)z };
}
}

float TownRoute_LegSeconds(const TownSite& a, const TownSite& b, float radius) {
    if (radius <= 0.0f) return 0.0f;
    const double angle = RouteAngle(a.dir, b.dir);
    if (angle < 0.0) return 0.0f;
    return (float)(angle * (double)radius / (double)kTownCaravanSpeed);
}

bool TownRoute_At(const TownSite& a, const TownSite& b, float radius, double worldTime, TownRouteState* out) {
    if (!out || radius <= 0.0f || worldTime < 0.0) return false;
    const double angle = RouteAngle(a.dir, b.dir);
    if (angle < 0.0) return false;
    const double leg = (double)TownRoute_LegSeconds(a, b, radius);
    const double wait = (double)kTownCaravanWaitSeconds;
    const double cycle = 2.0 * wait + 2.0 * leg;
    const double phase = (double)Town_Hash(((uint64_t)a.seed << 32) | (uint64_t)b.seed, 0x9e3779b9u) * (1.0 / 4294967296.0) * cycle;
    const double local = std::fmod(worldTime + phase, cycle);
    if (local < wait) {
        out->dir = a.dir; out->waiting = true; out->atTown = 0;
    } else if (local < wait + leg) {
        const double t = (local - wait) / leg;
        out->dir = RouteSlerp(a.dir, b.dir, t, angle);
        out->waiting = false; out->atTown = -1;
    } else if (local < 2.0 * wait + leg) {
        out->dir = b.dir; out->waiting = true; out->atTown = 1;
    } else {
        const double t = (local - (2.0 * wait + leg)) / leg;
        out->dir = RouteSlerp(b.dir, a.dir, t, angle);
        out->waiting = false; out->atTown = -1;
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
    TownSite RouteA() { TownSite a{}; a.dir = { 1.0f, 0.0f, 0.0f }; a.seed = 11; return a; }
    TownSite RouteB() { TownSite b{}; b.dir = { 0.0f, 1.0f, 0.0f }; b.seed = 22; return b; }
    // worldTime whose phase-shifted local phase is L.
    double RouteWorldTimeForLocal(double local, double phase, double cycle) {
        return std::fmod(local - phase + cycle, cycle);
    }
    void RoutePhaseCycle(const TownSite& a, const TownSite& b, double& phase, double& cycle) {
        const double leg = (double)TownRoute_LegSeconds(a, b, 1000.0f);
        cycle = 2.0 * (double)kTownCaravanWaitSeconds + 2.0 * leg;
        phase = (double)Town_Hash(((uint64_t)a.seed << 32) | (uint64_t)b.seed, 0x9e3779b9u) * (1.0 / 4294967296.0) * cycle;
    }
}

TEST(TownRoute, LegSecondsQuarterTurn) {
    const TownSite a = RouteA(), b = RouteB();
    EXPECT_NEAR(TownRoute_LegSeconds(a, b, 1000.0f), 1047.1975512f, 1e-3f);
    EXPECT_EQ(TownRoute_LegSeconds(a, b, 0.0f), 0.0f);
}

TEST(TownRoute, WaitingAtBothEnds) {
    const TownSite a = RouteA(), b = RouteB();
    double phase, cycle; RoutePhaseCycle(a, b, phase, cycle);
    const double leg = (double)TownRoute_LegSeconds(a, b, 1000.0f);
    const double wait = (double)kTownCaravanWaitSeconds;
    TownRouteState s{};
    ASSERT_TRUE(TownRoute_At(a, b, 1000.0f, RouteWorldTimeForLocal(900.0, phase, cycle), &s));
    EXPECT_TRUE(s.waiting); EXPECT_EQ(s.atTown, 0);
    EXPECT_EQ(s.dir.x, a.dir.x); EXPECT_EQ(s.dir.y, a.dir.y); EXPECT_EQ(s.dir.z, a.dir.z);
    ASSERT_TRUE(TownRoute_At(a, b, 1000.0f, RouteWorldTimeForLocal(wait + leg + 900.0, phase, cycle), &s));
    EXPECT_TRUE(s.waiting); EXPECT_EQ(s.atTown, 1);
    EXPECT_EQ(s.dir.x, b.dir.x); EXPECT_EQ(s.dir.y, b.dir.y); EXPECT_EQ(s.dir.z, b.dir.z);
}

TEST(TownRoute, MidpointSlerp) {
    const TownSite a = RouteA(), b = RouteB();
    double phase, cycle; RoutePhaseCycle(a, b, phase, cycle);
    const double leg = (double)TownRoute_LegSeconds(a, b, 1000.0f);
    TownRouteState s{};
    ASSERT_TRUE(TownRoute_At(a, b, 1000.0f, RouteWorldTimeForLocal((double)kTownCaravanWaitSeconds + leg / 2.0, phase, cycle), &s));
    EXPECT_FALSE(s.waiting); EXPECT_EQ(s.atTown, -1);
    EXPECT_NEAR(s.dir.x, 0.70710678f, 1e-3f);
    EXPECT_NEAR(s.dir.y, 0.70710678f, 1e-3f);
    EXPECT_NEAR(s.dir.z, 0.0f, 1e-3f);
}

TEST(TownRoute, RepeatsAfterCycle) {
    const TownSite a = RouteA(), b = RouteB();
    double phase, cycle; RoutePhaseCycle(a, b, phase, cycle);
    TownRouteState s1{}, s2{};
    ASSERT_TRUE(TownRoute_At(a, b, 1000.0f, 123.0, &s1));
    ASSERT_TRUE(TownRoute_At(a, b, 1000.0f, 123.0 + cycle, &s2));
    EXPECT_EQ(s1.waiting, s2.waiting); EXPECT_EQ(s1.atTown, s2.atTown);
    EXPECT_NEAR(s1.dir.x, s2.dir.x, 1e-6f);
    EXPECT_NEAR(s1.dir.y, s2.dir.y, 1e-6f);
    EXPECT_NEAR(s1.dir.z, s2.dir.z, 1e-6f);
}

TEST(TownRoute, BadInputs) {
    const TownSite a = RouteA(), b = RouteB();
    TownRouteState sentinel{ { 9.0f, 8.0f, 7.0f }, true, 42 };
    TownRouteState s = sentinel;
    EXPECT_FALSE(TownRoute_At(a, b, 0.0f, 0.0, &s));
    EXPECT_EQ(s.dir.x, sentinel.dir.x); EXPECT_EQ(s.dir.y, sentinel.dir.y); EXPECT_EQ(s.dir.z, sentinel.dir.z);
    EXPECT_EQ(s.waiting, sentinel.waiting); EXPECT_EQ(s.atTown, sentinel.atTown);
    s = sentinel;
    EXPECT_FALSE(TownRoute_At(a, b, 1000.0f, -1.0, &s));
    EXPECT_EQ(s.dir.x, sentinel.dir.x); EXPECT_EQ(s.dir.y, sentinel.dir.y); EXPECT_EQ(s.dir.z, sentinel.dir.z);
    EXPECT_EQ(s.waiting, sentinel.waiting); EXPECT_EQ(s.atTown, sentinel.atTown);
    EXPECT_FALSE(TownRoute_At(a, b, 1000.0f, 0.0, nullptr));
    EXPECT_FALSE(TownRoute_At(a, a, 1000.0f, 0.0, &s));
    TownSite anti = a; anti.dir = { -1.0f, 0.0f, 0.0f };
    EXPECT_FALSE(TownRoute_At(a, anti, 1000.0f, 0.0, &s));
}
#endif
