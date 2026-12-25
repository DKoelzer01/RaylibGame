// probe: how many 256 m windows centred on a river hold a stream's head
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <vector>

SCENARIO("world/s0-head-count") {
    s.tags = { "slow" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 600.0;
    s.record = false;
    s.step("count", 500.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        const PlanetField& f = *c.field;
        const RiverNetwork& net = *f.rivers();
        const std::vector<Vector3> heads = net.headDirs();
        std::vector<Vector3> mids;
        net.forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake) mids.push_back(Vector3Normalize(Vector3Add(l.a, l.b))); });
        const size_t step = mids.size() / 4000 + 1;
        int windows = 0, with = 0;
        for (size_t k = 0; k < mids.size(); k += step) {
            const Vector3 d = mids[k];
            const Vector3 e = Vector3Normalize(Vector3CrossProduct(fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }, d));
            const Vector3 n = Vector3CrossProduct(d, e);
            ++windows;
            for (const Vector3& h : heads) {
                const float up = Vector3DotProduct(h, d);
                if (up < 0.99f) continue;
                if (fabsf(f.radius * Vector3DotProduct(h, e) / up) < 126.0f && fabsf(f.radius * Vector3DotProduct(h, n) / up) < 126.0f) { ++with; break; }
            }
        }
        printf("HEADCOUNT heads %d, links %d, windows %d, with a head %d (%.1f%%)\n", (int)heads.size(), (int)mids.size(), windows, with, 100.0 * with / windows);
        fflush(stdout);
        return true;
    });
}
