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
constexpr float kStep = 3.0f; // m, the flood's grid
struct PathPt { Vector3 dir{}; float s = 0, lout = 0, E = 0, S = 0, M = 0, wsLevel = 0; int ws = 0; bool own = false; };
struct Plan {
    int id = 0;
    float level = 0;
    Vector3 centre{};
    std::vector<PathPt> path;
    int exitAt = 0;
    std::atomic<bool> done{ false };
    std::thread th;
};
std::unique_ptr<Plan> P;

float Bed(const PlanetField& f, Vector3 d) { // S0's ground, m over the sea
    const float floorM = std::floor(f.elevation(d, 0.0f)) - 40.0f;
    const auto solid = s0terrain::ScanColumn(f, nullptr, d, floorM, 100);
    return floorM + (float)((double)solid[0].z1Um * 1e-6);
}
float MeshTop(const Planetoid& body, const PlanetField& f, Vector3 d, float around) { // highest voxel solid, World::GroundAt's rule
    for (float a = around + 60.0f; a > around - 60.0f; a -= 0.25f)
        if (body.densityAt(Vector3Scale(d, f.radius + a)) >= ISO_LEVEL) return a;
    return NAN;
}

// A flood from the lake's water, taking first the cells whose path crosses the lowest ground (the sill). scan: S0's ground.
void Flood(const PlanetField& f, const std::vector<Vector3>& seeds, Vector3 centre, float L, bool scan, Plan* keep, const char* name) {
    const RiverNetwork* net = f.rivers();
    const float R = f.radius;
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(centre, fabsf(centre.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, centre);
    auto key = [](int i, int j) { return ((uint64_t)(uint32_t)i << 32) | (uint32_t)j; };
    auto dirAt = [&](int i, int j) {
        return Vector3Normalize(Vector3Add(centre, Vector3Scale(Vector3Add(Vector3Scale(t1, i * kStep), Vector3Scale(t2, j * kStep)), 1.0f / R)));
    };
    struct Node { int i, j, from, dry; float g, sill; bool own; };
    std::vector<Node> nodes;
    std::unordered_set<uint64_t> seen;
    using Q = std::pair<float, int>;
    std::priority_queue<Q, std::vector<Q>, std::greater<Q>> q;
    float lowest = L, lowestSill = 1e9f;
    auto add = [&](int i, int j, int from, int dry, float sill) {
        if (!seen.insert(key(i, j)).second) return;
        const Vector3 d = dirAt(i, j);
        const float g = scan ? Bed(f, d) : f.elevation(d);
        if (g >= L) return; // (ground under sea level is ground: a lake's bed can lie there; the sea is such ground with no water source)
        const PlanetField::WaterSource ws = f.waterSourceAt(d);
        bool own = false;
        if (ws.kind != 0 && g < ws.level) {
            own = ws.kind == 2 && std::fabs(ws.level - L) < 0.05f;
            if (!own) return;
        }
        const float s = own ? sill : std::max(sill, g);
        nodes.push_back({ i, j, from, own ? 0 : dry + 1, g, s, own });
        q.push({ s, (int)nodes.size() - 1 });
    };
    for (const Vector3& d : seeds) {
        const float k = Vector3DotProduct(d, centre);
        const Vector3 off = Vector3Scale(Vector3Subtract(Vector3Scale(d, 1.0f / k), centre), R);
        add((int)lroundf(Vector3DotProduct(off, t1) / kStep), (int)lroundf(Vector3DotProduct(off, t2) / kStep), -1, 0, -1e9f);
    }
    // Targets: the first dry cell reached that lies this far under the level; the sill to it is the least there is.
    const float targets[] = { 0.1f, 0.5f, 2.0f, 10.0f };
    int hit[4] = { -1, -1, -1, -1 };
    size_t pops = 0;
    while (!q.empty() && pops < 600000) {
        const int n = q.top().second;
        q.pop();
        ++pops;
        const Node c = nodes[n];
        for (int t = 0; t < 4; ++t)
            if (hit[t] < 0 && !c.own && c.g < L - targets[t] && c.sill < L) hit[t] = n;
        if (!c.own) lowest = std::min(lowest, c.g);
        if (hit[3] >= 0 || (hit[2] >= 0 && L < 10.0f)) break;
        if (c.dry >= (int)(500.0f / kStep)) continue;
        add(c.i + 1, c.j, n, c.dry, c.sill);
        add(c.i - 1, c.j, n, c.dry, c.sill);
        add(c.i, c.j + 1, n, c.dry, c.sill);
        add(c.i, c.j - 1, n, c.dry, c.sill);
    }
    int sea = 0;
    for (const Node& n : nodes) sea += n.g <= 0.0f;
    printf("LAKECHK flood %s: %zu cells popped, lowest dry ground reached %.2f (drop %.2f); %d cells under sea level met\n", name, pops, lowest, L - lowest, sea);
    int use = -1;
    for (int t = 0; t < 4; ++t) {
        if (hit[t] < 0) { printf("LAKECHK flood %s: no dry cell > %.1f m under the level reached\n", name, targets[t]); continue; }
        const Node& h = nodes[hit[t]];
        printf("LAKECHK flood %s: ground %.1f m under the level reached over a sill at %.2f (water %.2f m deep over the sill), %d m of dry path\n",
               name, targets[t], h.sill, L - h.sill, (int)(h.dry * kStep));
        use = hit[t];
    }
    if (!keep) return;
    if (use < 0) { // closed: still draw a path, to the lowest ground the flood met (in the lake's own water)
        for (size_t n = 0; n < nodes.size(); ++n)
            if (use < 0 || nodes[n].g < nodes[use].g) use = (int)n;
        if (use < 0) return;
        printf("LAKECHK flood %s: closed; path drawn to the lowest ground met, %.2f\n", name, nodes[use].g);
    }
    std::vector<int> chain;
    for (int n = use; n >= 0; n = nodes[n].from) chain.push_back(n);
    std::reverse(chain.begin(), chain.end());
    int first = 0; // the last own-water cell
    for (size_t k = 0; k < chain.size(); ++k) if (nodes[chain[k]].own) first = (int)k;
    const int begin = std::max(0, first - 10);
    float s = 0;
    for (int k = begin; k < (int)chain.size(); ++k) {
        const Node& c = nodes[chain[k]];
        PathPt p;
        p.dir = dirAt(c.i, c.j);
        p.s = s;
        s += kStep;
        p.own = c.own;
        float lv = 0, lout = -1;
        p.lout = net->lakeAt(p.dir, lv, lout) ? lout : -1.0f;
        const PlanetField::WaterSource ws = f.waterSourceAt(p.dir);
        p.ws = ws.kind;
        p.wsLevel = ws.kind ? ws.level : 0.0f;
        if (k == first + 1) keep->exitAt = (int)keep->path.size();
        keep->path.push_back(p);
    }
}

void Measure(const PlanetField* f) {
    const RiverNetwork* net = f->rivers();
    const PlanetErosion* ero = f->diagErosion();
    const RiverNetwork::LakeInfo& li = net->lakeInfo(P->id);
    P->level = li.level;
    P->centre = li.dir;
    std::vector<Vector3> seeds;
    for (const auto& c : net->lakeCellMap())
        if (c.second == P->id) seeds.push_back(ero->flowDir(c.first));
    printf("LAKECHK lake %d: level %.2f, cells %d, depth %.2f, r %.0f, outlet %d, dir %.6f %.6f %.6f\n", P->id, li.level, li.cells, li.depth, li.r,
           (int)net->diagLakeOutlets()[P->id], li.dir.x, li.dir.y, li.dir.z);
    Flood(*f, seeds, li.dir, li.level, false, nullptr, "elevation");
    Flood(*f, seeds, li.dir, li.level, true, P.get(), "s0-ground");
    fflush(stdout);
}

struct Read { bool in = false; float surf = NAN; };
Read ReadAt(ScenarioCtx& c, const PathPt& p) {
    Read r;
    const float h = p.S + 0.1f;
    s0spot::Sample s;
    if (!s0world::Query(*c.body, Vector3Scale(p.dir, c.field->radius + h), s)) return r;
    r.in = true;
    if (!std::isnan(s.surfM)) r.surf = h + (s.surfM - s.heightM);
    return r;
}
void Report(ScenarioCtx& c, const char* when) {
    const s0world::World* w = s0world::Active();
    const long long tick = w && w->view().now ? (long long)w->view().now->tick : -1;
    printf("LAKECHK s0 %s: water tick %lld, sim %.1f s\n", when, tick, c.T);
    for (const PathPt& p : P->path) {
        const Read r = ReadAt(c, p);
        printf("LAKECHK w %s s %.0f in %d surf %.3f depth %.3f\n", when, p.s, (int)r.in, r.surf, std::isnan(r.surf) ? 0.0f : r.surf - p.S);
    }
    fflush(stdout);
}
void View(ScenarioCtx& c) {
    const PathPt& x = P->path[P->exitAt];
    const PathPt& far = P->path[std::min((int)P->path.size() - 1, P->exitAt + 20)];
    const float R = c.field->radius;
    const Vector3 at = Vector3Scale(x.dir, R + P->level);
    Vector3 along = Vector3Subtract(Vector3Scale(far.dir, R), Vector3Scale(x.dir, R));
    along = Vector3Subtract(along, Vector3Scale(x.dir, Vector3DotProduct(along, x.dir)));
    along = Vector3Length(along) > 0.1f ? Vector3Normalize(along) : Vector3Normalize(Vector3CrossProduct(x.dir, { 0, 1, 0 }));
    // beyond the exit, looking back over it at the lake
    const Vector3 eye = Vector3Add(Vector3Scale(x.dir, R + P->level + 30.0f), Vector3Scale(along, 55.0f));
    c.camera(eye, at, x.dir);
}
int gPhase = 0;
float gFrom = 0;
long long gTick0 = 0;
} // namespace

SCENARIO("diag/s0-lake-check") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 850.0;
    s.step("the flood and the path", 600.0, [](ScenarioCtx& c) {
        c.waitingForWall("the flood");
        if (!P) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            P = std::make_unique<Plan>();
            P->id = atoi(getenv("LAKE_ID"));
            const PlanetField* f = c.field;
            P->th = std::thread([f] { Measure(f); P->done = true; });
        }
        if (!P->done) return false;
        P->th.join();
        if (P->path.empty()) { c.fail("no leak path on S0's ground"); return true; }
        for (PathPt& p : P->path) {
            p.E = c.field->elevation(p.dir);
            p.S = Bed(*c.field, p.dir);
            p.M = MeshTop(*c.body, *c.field, p.dir, p.E);
            printf("LAKECHK g s %.0f own %d lout %.0f ws %d wslevel %.2f elev %.2f s0 %.2f voxel %.2f level %.2f\n", p.s, (int)p.own, p.lout, p.ws,
                   p.wsLevel, p.E, p.S, p.M, P->level);
        }
        printf("LAKECHK exit at s %.0f\n", P->path[P->exitAt].s);
        fflush(stdout);
        const PathPt& x = P->path[P->exitAt];
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(x.dir, c.field->radius + std::max(P->level, x.M) + 4.0f)));
        player.flyMode = true;
        return true;
    });
    s.step("the window at the shore", 200.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingForWall("S0's window over the path");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || !ReadAt(c, P->path[P->exitAt]).in) return false;
        if (gPhase == 0) { gPhase = 1; gTick0 = (long long)w->view().now->tick; gFrom = c.t; Report(c, "start"); }
        if (c.t - gFrom < 3.0f || !WorldIdle()) return false;
        c.shot("lake-start", 100.0);
        return true;
    });
    s.step("three minutes", 600.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingForWall("3 minutes of water");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        // 7200 water ticks = 180 s; give up at 300 s of wall wait and report what there was.
        if ((long long)w->view().now->tick - gTick0 < 7200 && c.t < 300.0f) return false;
        Report(c, "after");
        c.shot("lake-after", 100.0);
        return true;
    });
}
