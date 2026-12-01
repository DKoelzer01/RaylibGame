// perf/elevation-cost (#2524): what one PlanetField::elevation() call costs by its distance from a river, so a change to
// the rivers' part of the ground (the corridor, the detail mask, the low bank) shows its chunk-build cost. Points on a 10 m
// grid 3 km across at seed 42's start, split by the nearest river: in its channel and bank (under 20 m past the water),
// in its valley's reach (under 175 m) and away from rivers. One thread, the footprint chunk builds use at the finest
// level (1 m); the second of two passes is timed (the first fills the per-thread caches).
// Reported only (timing is meaningful on a quiet -O3 build: tools/slot.sh quiet, -DRAYLIBGAME_FAST_BUILD=OFF).
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include "raymath.h"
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
}
