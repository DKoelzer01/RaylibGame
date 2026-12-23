// world/lake-census (#2516 step 6 slice 1): how wrong today's lakes are. Every lake of the planet against the run-time ground:
// dry floor (cell centres over the level), open shore (a ray from a shore cell outwards where the lake's water ends over ground
// more than 0.5 m under it), level steps at inlets and the outlet, depth. Measuring only, no budgets.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <thread>
#include <vector>

namespace {
struct Lake {
    std::vector<Vector3> cells;
    std::vector<std::pair<Vector3, Vector3>> shore;
    float low = 1e30f, maxDry = 0, maxStep = 0, inWorst = 0, outWorst = 0;
    int dry = 0, rays = 0, open = 0, unended = 0, in = 0, inUp = 0, inDrop = 0, out = 0, outUp = 0, outDrop = 0;
};

void Census(const PlanetField& f) {
    const RiverNetwork& net = *f.rivers();
    const float R = f.radius;
    std::vector<Lake> L;
    auto lake = [&](int id) -> Lake& { if (id >= (int)L.size()) L.resize(id + 1); return L[id]; };
    net.forEachLakeCell([&](int id, Vector3 d) { lake(id).cells.push_back(d); });
    net.forEachLakeShore([&](int id, Vector3 a, Vector3 b) { lake(id).shore.push_back({ a, b }); });
    const int T = 6;
    std::vector<std::thread> pool;
    for (int t = 0; t < T; ++t) pool.emplace_back([&, t] {
        for (int id = t; id < (int)L.size(); id += T) {
            Lake& k = L[id];
            if (k.cells.empty()) continue;
            const float level = net.lakeInfo(id).level;
            for (Vector3 d : k.cells) {
                const float g = f.elevation(d, 0.0f);
                k.low = std::min(k.low, g);
                if (g > level) { ++k.dry; k.maxDry = std::max(k.maxDry, g - level); }
            }
            for (const auto& [a, b] : k.shore) {
                const float len = Vector3Distance(a, b) * R;
                if (len < 1.0f) continue;
                ++k.rays;
                bool ended = false;
                for (float x = 5.0f; x <= len + 150.0f && !ended; x += 5.0f) {
                    const Vector3 q = Vector3Normalize(Vector3Lerp(a, b, x / len));
                    const float g = f.elevation(q, 0.0f);
                    if (g >= level - 0.05f) { ended = true; break; } // a proper shore
                    const float w = f.waterElevation(q, 0.0f);
                    if (w < level - 0.5f) { // our water ends here over lower ground
                        ended = true;
                        const float step = level - std::max(g, w);
                        if (step > 0.5f) { ++k.open; k.maxStep = std::max(k.maxStep, step); }
                    }
                }
                if (!ended) ++k.unended;
            }
        }
    });
    for (auto& th : pool) th.join();
    // Inlets and outlets: links with one end in a lake's cells. A link's levels run a (upstream) to b.
    net.forEachLink([&](const RiverNetwork::Link& l) {
        float va, vb, oa = 1e9f, ob = 1e9f;
        int ia = -1, ib = -1;
        if (!net.lakeAt(Vector3Normalize(l.a), va, oa, ia) || oa > 0.0f) ia = -1;
        if (!net.lakeAt(Vector3Normalize(l.b), vb, ob, ib) || ob > 0.0f) ib = -1;
        if (ib >= 0 && ia != ib && ib < (int)L.size()) { // inlet: the river's level where it is in the lake
            Lake& k = L[ib];
            const float d = l.lb - net.lakeInfo(ib).level;
            ++k.in; k.inUp += d < -0.05f; k.inDrop += d > 0.05f;
            if (fabsf(d) > fabsf(k.inWorst)) k.inWorst = d;
        }
        if (ia >= 0 && ia != ib && ia < (int)L.size()) { // outlet: the first level outside the lake
            Lake& k = L[ia];
            const float d = l.lb - net.lakeInfo(ia).level;
            ++k.out; k.outUp += d > 0.05f; k.outDrop += d < -0.05f;
            if (fabsf(d) > fabsf(k.outWorst)) k.outWorst = d;
        }
    });
    printf("LMETA,radius %.0f,seed %u,lakes %zu,cell %.1f\n", R, f.terrainSeed(), L.size(), net.cellSize());
    printf("LHEAD,id,lat,lon,level,bakeDepth,groundDepth,cells,dry,maxDry,rays,open,maxStep,unended,in,inUp,inDrop,inWorst,out,outUp,outDrop,outWorst\n");
    for (int id = 0; id < (int)L.size(); ++id) {
        const Lake& k = L[id];
        const RiverNetwork::LakeInfo& i = net.lakeInfo(id);
        printf("LAKE,%d,%.5f,%.5f,%.2f,%.2f,%.2f,%d,%d,%.2f,%d,%d,%.2f,%d,%d,%d,%d,%.2f,%d,%d,%d,%.2f\n", id,
               asinf(i.dir.y) * RAD2DEG, atan2f(i.dir.z, i.dir.x) * RAD2DEG, i.level, i.depth, i.level - k.low, i.cells,
               k.dry, k.maxDry, k.rays, k.open, k.maxStep, k.unended, k.in, k.inUp, k.inDrop, k.inWorst, k.out, k.outUp, k.outDrop, k.outWorst);
    }
}
} // namespace

SCENARIO("world/lake-census") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 1500.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("census", 1500.0, [](ScenarioCtx& c) {
        if (!c.check("a river network", c.field->rivers() != nullptr)) return true;
        Census(*c.field);
        fflush(stdout);
        return true;
    });
}
