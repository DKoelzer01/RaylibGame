// water/lake-margin-river (#5828): with RAYLIBGAME_LAKE_RIVER a river a little over or under a lake keeps its water in the
// lake's margin, the water step beside it stays small, its ground does not follow the live flow, and with the switch off
// the same points give the lake's level over raised ground.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {
constexpr float kStep = 1.0f;    // voxel.cpp kLakeRiverStep
constexpr float kRaised = 4.8f;  // m from the lake's cells the shore raise is whole
constexpr int kPoints = 40;      // of each kind

struct Point { Vector3 dir, side; float level, lake, half; int piece; };

// Centreline points by a lake's cells whose river stands 0.2 .. kStep m over (sign 1) or under (sign -1) the lake.
std::vector<Point> Find(const RiverNetwork& net, float sign) {
    std::vector<Point> out;
    int skip = 0;
    net.forEachLink([&](const RiverNetwork::Link& l) {
        if (l.inLake || (int)out.size() >= kPoints) return;
        const Vector3 a = Vector3Normalize(l.a), b = Vector3Normalize(l.b);
        const Vector3 m = Vector3Normalize(Vector3Lerp(a, b, 0.5f));
        float lv = 0.0f, lo = 0.0f;
        if (!net.lakeAt(m, lv, lo) || lo <= 0.0f || lo >= kRaised) return;
        const RiverNetwork::Hit rh = net.nearest(m, 60.0f);
        const float over = sign * (rh.level - lv);
        if (!rh.found || rh.dist >= 0.5f * rh.halfWidth || over < 0.2f || over > kStep) return;
        if (skip++ % 3) return; // (spread over the planet)
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(m, Vector3Normalize(Vector3Subtract(b, a))));
        out.push_back({ m, side, rh.level, lv, rh.halfWidth, rh.piece });
    });
    return out;
}

// The highest water standing over its neighbour, 1 m apart, across the channel and both banks.
float WaterStep(const PlanetField& f, const Point& p) {
    float worst = 0.0f, prevW = PlanetField::kNoWater, prevTop = 0.0f;
    const int r = (int)p.half + 8;
    for (int x = -r; x <= r; ++x) {
        const Vector3 d = Vector3Normalize(p.dir + p.side * ((float)x / f.radius));
        const float w = f.waterElevation(d, 1.0f), h = f.elevation(d, 1.0f);
        const bool wet = w != PlanetField::kNoWater && w > h;
        const float top = wet ? w : h;
        if (x > -r) {
            if (wet) worst = std::max(worst, w - prevTop);
            if (prevW != PlanetField::kNoWater) worst = std::max(worst, prevW - top);
        }
        prevW = wet ? w : PlanetField::kNoWater;
        prevTop = top;
    }
    return worst;
}
} // namespace

SCENARIO("water/lake-margin-river") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 300.0;
    s.record = false;
    s.step("the channel holds water, off and on", 200.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a baked river network", net && net->bakeNative())) return true;
        const bool was = PlanetField::LakeRiver();
        for (float sign : { 1.0f, -1.0f }) {
            const char* kind = sign > 0.0f ? "over" : "under";
            const std::vector<Point> pts = Find(*net, sign);
            const int n = (int)pts.size();
            int wetOn = 0, asToday = 0, steps = 0, held = 0, moved = 0;
            float worst = 0.0f;
            std::vector<float> on;
            PlanetField::SetLakeRiver(true);
            for (const Point& p : pts) {
                const float w = f.waterElevation(p.dir, 1.0f), h = f.elevation(p.dir, 1.0f);
                on.push_back(h);
                wetOn += std::fabs(w - p.level) < 0.01f && h < w;
                const float st = WaterStep(f, p);
                worst = std::max(worst, st);
                steps += st <= kStep + 0.55f;
            }
            // A dammed river: the live hit narrows to nothing, the ground stays.
            for (const Point& p : pts) net->setReachFlow(p.piece, 0.0f);
            std::vector<int> changed;
            net->stepFlow(3600.0f, changed);
            for (size_t i = 0; i < pts.size(); ++i) {
                moved += net->nearest(pts[i].dir, 60.0f).halfWidth < pts[i].half - 0.1f;
                held += f.elevation(pts[i].dir, 1.0f) == on[i];
            }
            for (const Point& p : pts) net->clearReachFlow(p.piece);
            net->stepFlow(3600.0f, changed);
            PlanetField::SetLakeRiver(false);
            for (size_t i = 0; i < pts.size(); ++i) {
                const float w = f.waterElevation(pts[i].dir, 1.0f), h = f.elevation(pts[i].dir, 1.0f);
                // Today: the lake's level over a higher river, the river's own under the lake, and the margin's raised ground.
                const float today = sign > 0.0f ? pts[i].lake : pts[i].level;
                asToday += std::fabs(w - today) < 0.01f && h >= pts[i].lake + 0.29f;
            }
            printf("lake-margin-river: %s: points %d, wet on %d, step within %d (worst %.2f m), flow moved %d, ground held %d, off as today %d\n",
                   kind, n, wetOn, steps, worst, moved, held, asToday);
            c.check(std::string(kind) + ": points found", n >= 10);
            c.check(std::string(kind) + ": the river's level over its bed", wetOn * 10 >= n * 9);
            c.check(std::string(kind) + ": water steps within the bound", steps * 10 >= n * 9);
            c.check(std::string(kind) + ": the flow change reaches the river", moved * 2 >= n);
            c.check(std::string(kind) + ": the ground does not follow the flow", held == n);
            c.check(std::string(kind) + ": off, today's water and ground", asToday * 10 >= n * 9);
        }
        PlanetField::SetLakeRiver(was);
        return true;
    });
}
