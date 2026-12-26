// diag/s0-lake-check (#6398): one generated lake (LAKE_ID), never for merge. The count's ground (elevation()) against the
// game's ground (S0's ScanColumn and the voxel density) along the leak path, then S0's water there for 3 minutes.
#include "scenario.h"
#include "player.h"
#include "voxel.h"
#include "rivers.h"
#include "erosion.h"
#include "world.h"
#include "s0terrain.h"
#include "s0world.h"
#include "s0spot.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <memory>
#include <queue>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
// LAKE_DIR="x y z": the lake holding that direction (a dropped one: none). A 240 m cross-section through its deepest point,
// S0's surface and ground along it at start and after 3 minutes.
struct Pt { Vector3 dir{}; float s = 0, ground = 0; bool lake = false; };
struct Plan {
    float level = 0; bool lake = false; Vector3 mid{}, t{};
    std::vector<Pt> path;
    std::atomic<bool> done{ false };
    std::thread th;
};
std::unique_ptr<Plan> P;
float Bed(const PlanetField& f, Vector3 d) {
    const float floorM = std::floor(f.elevation(d, 0.0f)) - 40.0f;
    const auto solid = s0terrain::ScanColumn(f, nullptr, d, floorM, 100);
    return floorM + (float)((double)solid[0].z1Um * 1e-6);
}
void Measure(const PlanetField* f) {
    const RiverNetwork* net = f->rivers();
    const PlanetErosion* ero = f->testErosion();
    Vector3 d{ 0, 1, 0 };
    sscanf(getenv("LAKE_DIR"), "%f %f %f", &d.x, &d.y, &d.z);
    d = Vector3Normalize(d);
    float lv = 0, lo = 0; int id = -1;
    Vector3 deep = d;
    float low = 1e30f;
    if (net->lakeAt(d, lv, lo, id) && lo < 2.0f * RiverNetwork::kLakeMargin) {
        const RiverNetwork::LakeInfo& li = net->lakeInfo(id);
        P->lake = true; P->level = li.level;
        for (const auto& c : ero->filledCells()) {
            const Vector3 q = ero->flowDir(c.first);
            float l2, o2; int id2;
            if (!net->lakeAt(q, l2, o2, id2) || o2 > 0.0f || id2 != id) continue;
            const float g = f->elevation(q);
            if (g < low) { low = g; deep = q; }
        }
        printf("LAKEHOLD lake %d level %.2f cells %d depth %.2f, deepest cell ground %.2f\n", id, li.level, li.cells, li.depth, low);
    } else {
        P->level = f->elevation(d) + 1.0f;
        printf("LAKEHOLD no lake here (dropped), ground %.2f\n", P->level - 1.0f);
    }
    const Vector3 t = Vector3Normalize(Vector3CrossProduct(deep, fabsf(deep.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    P->mid = deep; P->t = t;
    for (float s = -120.0f; s <= 120.0f; s += 4.0f) {
        Pt p; p.s = s;
        p.dir = Vector3Normalize(Vector3Add(deep, Vector3Scale(t, s / f->radius)));
        p.ground = Bed(*f, p.dir);
        const PlanetField::WaterSource ws = f->waterSourceAt(p.dir);
        p.lake = ws.kind == 2 && P->lake && std::fabs(ws.level - P->level) < 0.01f;
        P->path.push_back(p);
    }
}
bool ReadAt(ScenarioCtx& c, const Pt& p, float& surf) {
    const float h = p.ground + 0.1f;
    s0spot::Sample s;
    surf = NAN;
    if (!s0world::Query(*c.body, Vector3Scale(p.dir, c.field->radius + h), s)) return false;
    if (!std::isnan(s.surfM)) surf = h + (s.surfM - s.heightM);
    return true;
}
void Report(ScenarioCtx& c, const char* when) {
    const s0world::World* w = s0world::Active();
    int in = 0, wet = 0, should = 0; float minS = 1e30f, maxS = -1e30f, mid = NAN;
    for (const Pt& p : P->path) {
        float surf;
        if (!ReadAt(c, p, surf)) continue;
        ++in;
        const bool w2 = !std::isnan(surf) && surf > p.ground + 0.05f;
        if (p.lake && p.ground < P->level - 0.2f) { ++should; if (w2) { ++wet; minS = std::min(minS, surf); maxS = std::max(maxS, surf); } }
        if (p.s == 0.0f) mid = surf;
        printf("LAKEHOLD w %s s %.0f ground %.3f surf %.3f lake %d level %.3f\n", when, p.s, p.ground, surf, (int)p.lake, P->level);
    }
    printf("LAKEHOLD sum %s: tick %lld, level %.3f, points in window %d, under the level %d of them wet %d, surface %.3f..%.3f, at the deepest %.3f\n",
           when, w && w->view().now ? (long long)w->view().now->tick : -1, P->level, in, should, wet, wet ? minS : NAN, wet ? maxS : NAN, mid);
    fflush(stdout);
}
void View(ScenarioCtx& c) {
    const float R = c.field->radius;
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(P->mid, P->t));
    const Vector3 at = Vector3Scale(P->mid, R + P->level);
    c.camera(Vector3Add(Vector3Scale(P->mid, R + P->level + 40.0f), Vector3Scale(side, 70.0f)), at, P->mid);
}
int gPhase = 0;
float gFrom = 0;
long long gTick0 = 0;
} // namespace

SCENARIO("diag/s0-lake-hold") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 850.0;
    s.step("the cross-section", 600.0, [](ScenarioCtx& c) {
        c.waitingForWall("the section");
        if (!P) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            P = std::make_unique<Plan>();
            const PlanetField* f = c.field;
            P->th = std::thread([f] { Measure(f); P->done = true; });
        }
        if (!P->done) return false;
        P->th.join();
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(P->mid, c.field->radius + P->level + 6.0f)));
        player.flyMode = true;
        return true;
    });
    s.step("the window", 200.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingForWall("S0's window");
        const s0world::World* w = s0world::Active();
        float surf;
        if (!w || !w->view().now || !ReadAt(c, P->path[P->path.size() / 2], surf)) return false;
        if (gPhase == 0) { gPhase = 1; gTick0 = (long long)w->view().now->tick; gFrom = c.t; Report(c, "start"); }
        if (c.t - gFrom < 3.0f || !WorldIdle()) return false;
        c.shot("hold-start", 100.0);
        return true;
    });
    s.step("three minutes", 600.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingForWall("3 minutes of water");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        if ((long long)w->view().now->tick - gTick0 < 7200 && c.t < 300.0f) return false;
        Report(c, "after");
        c.shot("hold-after", 100.0);
        return true;
    });
}
