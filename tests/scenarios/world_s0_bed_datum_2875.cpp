// world/s0-bed-datum-2875 (#2875): a measurement run, not a gate - the reviewer reads stdout. Is S0's bed at a
// river column the density top over the carved channel, or does the live window raise it? Per column: the generated
// elevation, the SampleGround bed and natural bed (m above sea level), and the nearest river's level, distance and
// half width, so a raised bed can be read against the carved channel and the water it should hold.
#include "s0terrain.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include "scenario.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {
// Probe an 8 x 8 m patch centred on target: one 64 m window floored 32 m below the target's elevation, so the
// whole channel sits well inside the box. False when SampleGround fails.
bool ProbeSite(const PlanetField& f, Vector3 target, const char* label) {
    s0terrain::Rect r = s0terrain::Centred(target, 8, 8);
    r.floorM = std::floor(f.elevation(target, 0.0f) - 32.0f); // 32 m below the target, m above sea level
    r.nz = 64;                                                // 64 m of layers over the floor
    s0terrain::Table t;
    std::string why;
    if (!s0terrain::SampleGround(f, nullptr, r, t, &why, nullptr, 1)) {
        printf("beddatum %s: SampleGround failed: %s\n", label, why.c_str());
        return false;
    }
    const RiverNetwork* net = f.rivers();
    for (int j = 0; j < t.ny; ++j) {
        for (int i = 0; i < t.nx; ++i) {
            const Vector3 d = t.columnDir(i, j, f.radius);
            const size_t q = (size_t)j * (size_t)t.nx + (size_t)i;
            const RiverNetwork::Hit hit = net ? net->nearest(d, 60.0f) : RiverNetwork::Hit{};
            printf("beddatum %s i=%d j=%d elev=%.3f bed=%.3f natural=%.3f level=%.3f dist=%.1f half=%.1f\n",
                   label, i, j, (double)f.elevation(d, 0.0f),
                   (double)(t.floorM + t.bedUm[q] * 1e-6), (double)(t.floorM + t.naturalUm[q] * 1e-6),
                   hit.found ? (double)hit.level : -999.0, (double)hit.dist, (double)hit.halfWidth);
        }
    }
    const RiverNetwork::Hit hit = net ? net->nearest(target, 60.0f) : RiverNetwork::Hit{};
    printf("beddatum %s target elev=%.3f level=%.3f\n", label, (double)f.elevation(target, 0.0f),
           hit.found ? (double)hit.level : -999.0);
    return true;
}
}

SCENARIO("world/s0-bed-datum-2875") {
    s.tags = { "world", "water", "terrain", "bakes" };
    s.world = ScenarioWorld::Planet;
    s.seed = 9;
    s.timeout = 1200.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("diagnostics", 900.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        std::vector<Vector3> dirs;
        std::vector<float> levels;
        net->longestPath(5.0f, dirs, levels);
        if (!c.check("a long path", dirs.size() > 100)) return true;
        const float lat = -74.6565f * (float)M_PI / 180.0f, lon = -37.3872f * (float)M_PI / 180.0f;
        const Vector3 want{ std::cos(lat) * std::cos(lon), std::sin(lat), std::cos(lat) * std::sin(lon) };
        size_t best = 0;
        float bestDist = 1e30f;
        for (size_t i = 0; i < dirs.size(); ++i) {
            const float dist = Vector3Distance(dirs[i], want);
            if (dist < bestDist) { bestDist = dist; best = i; }
        }
        printf("beddatum seed9 walk %zu nearest index %zu level %.3f\n", dirs.size(), best, (double)levels[best]);
        c.check("SampleGround succeeded", ProbeSite(f, dirs[best], "seed9"));
        return true;
    });
}

SCENARIO("world/s0-bed-datum-42") {
    s.tags = { "world", "water", "terrain", "bakes" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 1200.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("diagnostics", 900.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        std::vector<Vector3> dirs;
        std::vector<float> levels;
        net->longestPath(5.0f, dirs, levels);
        if (!c.check("a long path", dirs.size() > 100)) return true;
        printf("beddatum seed42 index %zu level %.3f\n", (size_t)75, (double)levels[75]);
        c.check("SampleGround succeeded", ProbeSite(f, dirs[75], "seed42"));
        return true;
    });
}

SCENARIO("world/s0-bed-datum-7") {
    s.tags = { "world", "water", "terrain", "bakes" };
    s.world = ScenarioWorld::Planet;
    s.seed = 7;
    s.timeout = 1200.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("diagnostics", 900.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        std::vector<Vector3> dirs;
        std::vector<float> levels;
        net->longestPath(5.0f, dirs, levels);
        if (!c.check("a long path", dirs.size() > 100)) return true;
        printf("beddatum seed7 index %zu level %.3f\n", (size_t)100, (double)levels[100]);
        c.check("SampleGround succeeded", ProbeSite(f, dirs[100], "seed7"));
        return true;
    });
}
