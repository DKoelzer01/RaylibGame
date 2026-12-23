// perf/elevation-cost (#2524): what one PlanetField::elevation() call costs by its distance from a river, so a change to
// the rivers' part of the ground (the corridor, the detail mask, the low bank) shows its chunk-build cost. Points on a 10 m
// grid 3 km across at seed 42's start, split by the nearest river: in its channel and bank (under 20 m past the water),
// in its valley's reach (under 175 m) and away from rivers. One thread, the footprint chunk builds use at the finest
// level (1 m); the second of two passes is timed (the first fills the per-thread caches).
// The last step (#5708) times the rock lookup, ns per Strata_* call: 100000 points spread evenly over a 60 km sphere with
// heights, depths and continent values from the point's index, seed 42, so the set does not move when the terrain does.
// Each function's best of 5 passes, one thread.
// Reported only (timing is meaningful on a quiet -O3 build: tools/slot.sh quiet, -DRAYLIBGAME_FAST_BUILD=OFF).
#include "scenario.h"
#include "rivers.h"
#include "strata.h"
#include "voxel.h"
#include "world.h"
#include "raymath.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

SCENARIO("perf/elevation-cost") {
    s.tags = { "terrain", "perf" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 1.0 && WorldIdle(); });
    s.step("elevation by distance from a river", 150.0, [](ScenarioCtx& c) {
        if (!c.field || !c.body) { c.fail("no planet"); return true; }
        const PlanetField& pf = *c.field;
        const RiverNetwork* net = pf.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const Vector3 home = pf.findSpawnDir(c.body->seed);
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
        constexpr float kHalf = 1500.0f, kStep = 10.0f, kFp = 1.0f; // m
        const char* kName[3] = { "channel and bank", "valley reach", "away from rivers" };
        std::vector<Vector3> pts[3];
        for (float a = -kHalf; a <= kHalf; a += kStep)
            for (float b = -kHalf; b <= kHalf; b += kStep) {
                const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, a / pf.radius), Vector3Scale(t2, b / pf.radius))));
                const RiverNetwork::Hit h = net->nearest(d, 175.0f);
                pts[!h.found ? 2 : h.dist < h.halfWidth + 20.0f ? 0 : 1].push_back(d);
            }
        double sum = 0.0; // (keeps the calls from being dropped)
        for (int k = 0; k < 3; ++k) {
            double us = 0.0;
            for (int pass = 0; pass < 2; ++pass) {
                const double t0 = GetTime(); // wall-clock: a metric (the cost per call)
                for (const Vector3& d : pts[k]) sum += pf.elevation(d, kFp);
                us = (GetTime() - t0) * 1e6; // wall-clock: a metric
            }
            const double per = pts[k].empty() ? 0.0 : us / (double)pts[k].size();
            c.metric(std::string("elevation us per call (") + kName[k] + ")", per, "us");
            c.note(TextFormat("%s: %d points, %.2f us per call", kName[k], (int)pts[k].size(), per));
        }
        c.check("points by a river and away from one", !pts[0].empty() && !pts[1].empty() && !pts[2].empty(), TextFormat("%d %d %d (sum %.0f)", (int)pts[0].size(), (int)pts[1].size(), (int)pts[2].size(), sum));
        return true;
    });
    s.step("rock lookup cost", 60.0, [](ScenarioCtx& c) {
        constexpr int kN = 100000, kPasses = 5;
        constexpr float kR = 60000.0f; // m
        constexpr unsigned int kSeed = 42u;
        struct Point { Vector3 dir, s, p; float continent, h, depth; };
        std::vector<Point> pts(kN);
        std::vector<StrataColumn> cols(kN);
        for (int i = 0; i < kN; ++i) {
            Point& q = pts[i];
            const float y = 1.0f - 2.0f * ((float)i + 0.5f) / (float)kN, rad = std::sqrt(1.0f - y * y);
            const float lon = 2.39996323f * (float)i; // the golden angle
            q.dir = { rad * std::cos(lon), y, rad * std::sin(lon) };
            q.s = Vector3Scale(q.dir, kR);
            q.continent = -0.5f + 0.001f * (float)(i % 1301);   // sea floor to well inland
            q.h = -200.0f + (float)(i % 1709);                  // m
            q.depth = (float)(i % 797);                         // m: skin, blend, sediment and basement
            q.p = Vector3Scale(q.dir, kR + q.h - q.depth);
            cols[i] = Strata_Column(q.s, q.continent, kSeed);
        }
        double sum = 0.0; // (keeps the calls from being dropped)
        const auto time = [&](const char* name, auto&& call) {
            double best = 1e30;
            for (int pass = 0; pass < kPasses; ++pass) {
                const double t0 = GetTime(); // wall-clock: a metric (the cost per call)
                for (int i = 0; i < kN; ++i) sum += call(i);
                best = std::min(best, GetTime() - t0); // wall-clock: a metric
            }
            const double ns = best * 1e9 / (double)kN;
            c.metric(std::string(name) + " ns per call", ns, "ns");
            c.note(TextFormat("%s: %.1f ns per call", name, ns));
        };
        time("Strata_Column", [&](int i) { return (double)Strata_Column(pts[i].s, pts[i].continent, kSeed).offset; });
        time("Strata_RockAt", [&](int i) { return (double)Strata_RockAt(cols[i], pts[i].h, kSeed); });
        time("Strata_RockAtDepth", [&](int i) { return (double)Strata_RockAtDepth(cols[i], pts[i].p, pts[i].h, pts[i].depth, 1.0f, kSeed); });
        time("Strata_RockProvince", [&](int i) { return (double)Strata_RockProvince(pts[i].dir, kSeed, pts[i].depth); });
        // Each province Strata_Column picks takes its own path through the lookups: a set that lost one times less work.
        int in[3] = {};
        for (const StrataColumn& col : cols)
            if (col.province < 3) ++in[col.province];
        c.check("rock lookup points in every province", in[0] > 0 && in[1] > 0 && in[2] > 0,
                TextFormat("%d layered, %d granite, %d basalt (sum %.0f)", in[0], in[1], in[2], sum));
        return true;
    });
}
