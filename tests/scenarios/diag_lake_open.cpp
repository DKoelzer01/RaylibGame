// diag/lake-open-count (#6398, #5854): measurement only, not for merge. Every lake record of the river network and every
// bake pond the terrain keeps: flood from its water over ground under its level, and record dry ground reached.
#include "scenario.h"
#include "player.h"
#include "voxel.h"
#include "rivers.h"
#include "erosion.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <chrono>
#include <queue>
#include <memory>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
constexpr float kDryReach = 500.0f; // m of path over dry ground past the water
constexpr size_t kMaxCells = 4000000;

struct Body {
    bool pond = false;
    int id = 0;
    uint64_t pondId = 0;
    Vector3 dir{};
    float level = 0.0f;
    bool outlet = false;
    std::vector<Vector3> seeds;
    float distCentre = 0.0f, distNear = 0.0f;
    float drop[3] = { 0, 0, 0 }; // raw; without dry ground by an outlet river (+30 m); (+120 m)
    double volume = 0.0;
    long cells = 0;
    bool truncated = false;
    double dryVol = 0.0; bool budgetHit = false, intoLower = false;
};

struct Flood { float drop = 0.0f; double volume = 0.0; long cells = 0; bool truncated = false; double dryVol = 0.0; bool budgetHit = false, intoLower = false; };

// corridor < 0: none; else dry ground within a river's half width + corridor (river at or below the level) is a barrier.
Flood Run(const PlanetField& f, const Body& b, float step, float corridor) {
    Flood out;
    const RiverNetwork* net = f.rivers();
    const float R = f.radius, L = b.level;
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(b.dir, fabsf(b.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, b.dir);
    auto key = [](int i, int j) { return ((uint64_t)(uint32_t)i << 32) | (uint32_t)j; };
    auto dirAt = [&](int i, int j) {
        return Vector3Normalize(Vector3Add(b.dir, Vector3Scale(Vector3Add(Vector3Scale(t1, i * step), Vector3Scale(t2, j * step)), 1.0f / R)));
    };
    // state: 0 own water, 1 dry below the level, 2 boundary
    auto classify = [&](Vector3 d, float& g) {
        g = f.elevation(d);
        if (g >= L) return 2;
        const PlanetField::WaterSource ws = f.waterSourceAt(d);
        if (ws.kind != 0 && g < ws.level) {
            const bool own = b.pond ? (ws.kind == 3 && ws.pond == b.pondId) : (ws.kind == 2 && std::fabs(ws.level - L) < 0.05f);
            if (!own && ws.level < L - 0.5f) out.intoLower = true;
            return own ? 0 : 2;
        }
        return 1;
    };
    std::unordered_set<uint64_t> seen;
    struct Q { int i, j, dry; };
    std::deque<Q> q;
    const int budget = (int)(kDryReach / step);
    for (const Vector3& d : b.seeds) {
        const float k = Vector3DotProduct(d, b.dir);
        const Vector3 off = Vector3Scale(Vector3Subtract(Vector3Scale(d, 1.0f / k), b.dir), R);
        const int i = (int)lroundf(Vector3DotProduct(off, t1) / step), j = (int)lroundf(Vector3DotProduct(off, t2) / step);
        if (!seen.insert(key(i, j)).second) continue;
        float g;
        if (classify(dirAt(i, j), g) != 0) { seen.erase(key(i, j)); continue; }
        q.push_back({ i, j, 0 });
        out.volume += (double)(L - g) * step * step;
        ++out.cells;
    }
    while (!q.empty()) {
        const Q c = q.front();
        q.pop_front();
        const int ni[4] = { c.i + 1, c.i - 1, c.i, c.i }, nj[4] = { c.j, c.j, c.j + 1, c.j - 1 };
        for (int n = 0; n < 4; ++n) {
            if (!seen.insert(key(ni[n], nj[n])).second) continue;
            if (seen.size() > kMaxCells) { out.truncated = true; return out; }
            const Vector3 d = dirAt(ni[n], nj[n]);
            float g;
            const int s = classify(d, g);
            if (s == 2) continue;
            if (s == 0) { out.volume += (double)(L - g) * step * step; ++out.cells; q.push_front({ ni[n], nj[n], 0 }); continue; }
            if (corridor >= 0.0f && net) {
                const RiverNetwork::Hit rh = net->nearest(d, corridor + 60.0f);
                if (rh.found && rh.dist < rh.halfWidth + corridor && rh.level <= L + 0.5f) continue;
            }
            out.drop = std::max(out.drop, L - g);
            out.dryVol += (double)(L - g) * step * step;
            if (c.dry + 1 < budget) q.push_back({ ni[n], nj[n], c.dry + 1 }); else out.budgetHit = true;
        }
    }
    return out;
}

// The planned fix (#6398), measured: the lake's level lowered to the lowest rim its water gets out over (a priority flood
// from its deepest cell on elevation(); out: lower water, the sea, or 500 m past its water region).
struct Spill { float level = 0, depth = 0, carve = 0; long cells = 0; };
Spill Lower(const PlanetField& f, const Body& b, float step) {
    Spill out;
    const float R = f.radius, L = b.level;
    out.level = L;
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(b.dir, fabsf(b.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, b.dir);
    auto key = [](int i, int j) { return ((uint64_t)(uint32_t)i << 32) | (uint32_t)j; };
    auto dirAt = [&](int i, int j) {
        return Vector3Normalize(Vector3Add(b.dir, Vector3Scale(Vector3Add(Vector3Scale(t1, i * step), Vector3Scale(t2, j * step)), 1.0f / R)));
    };
    struct C { float g; int i, j, dry; bool operator<(const C& o) const { return g > o.g; } };
    int si = 0, sj = 0; float sg = 1e30f, highSeed = -1e30f;
    for (const Vector3& d : b.seeds) {
        const float k = Vector3DotProduct(d, b.dir);
        const Vector3 off = Vector3Scale(Vector3Subtract(Vector3Scale(d, 1.0f / k), b.dir), R);
        const int i = (int)lroundf(Vector3DotProduct(off, t1) / step), j = (int)lroundf(Vector3DotProduct(off, t2) / step);
        const float g = f.elevation(dirAt(i, j));
        highSeed = std::max(highSeed, g);
        if (g < sg) { sg = g; si = i; sj = j; }
    }
    if (sg >= L) return out;
    auto own = [&](const PlanetField::WaterSource& ws) {
        return b.pond ? (ws.kind == 3 && ws.pond == b.pondId) : (ws.kind == 2 && std::fabs(ws.level - L) < 0.05f);
    };
    std::priority_queue<C> q;
    std::unordered_set<uint64_t> seen{ key(si, sj) };
    q.push({ sg, si, sj, 0 });
    float S = sg;
    const int budget = (int)(kDryReach / step);
    while (!q.empty() && seen.size() < kMaxCells) {
        const C c = q.top();
        q.pop();
        S = std::max(S, c.g);
        if (S >= L) break; // the rim holds the level as it is
        const Vector3 d = dirAt(c.i, c.j);
        const PlanetField::WaterSource ws = f.waterSourceAt(d);
        const bool mine = own(ws);
        if (!mine && ws.kind != 0 && c.g < ws.level) {
            if (ws.level < S - 0.5f) { out.level = S; break; } // into lower water
            continue;
        }
        if ((c.g <= 0.0f && ws.kind == 0 && S > 0.0f) || c.dry >= budget) { out.level = S; break; }
        const int ni[4] = { c.i + 1, c.i - 1, c.i, c.i }, nj[4] = { c.j, c.j, c.j + 1, c.j - 1 };
        for (int n = 0; n < 4; ++n) {
            if (!seen.insert(key(ni[n], nj[n])).second) continue;
            const float g = f.elevation(dirAt(ni[n], nj[n]));
            if (g < L) q.push({ g, ni[n], nj[n], mine ? 0 : c.dry + 1 });
        }
    }
    if (out.level >= L) return out;
    // What is left: the ground under the new level connected to the deepest cell.
    float lowest = sg;
    std::unordered_set<uint64_t> in{ key(si, sj) };
    std::vector<std::pair<int, int>> st;
    if (sg < out.level - 0.05f) st.push_back({ si, sj });
    while (!st.empty() && in.size() < kMaxCells) {
        const auto [i, j] = st.back();
        st.pop_back();
        const Vector3 d = dirAt(i, j);
        const float g = f.elevation(d);
        const PlanetField::WaterSource ws = f.waterSourceAt(d);
        const bool mine = own(ws);
        if (!mine && ws.kind != 0 && g < ws.level) continue; // other water: a barrier, as in the flood
        if (mine) ++out.cells; // the generated water stays inside the lake's own region
        lowest = std::min(lowest, g);
        const int ni[4] = { i + 1, i - 1, i, i }, nj[4] = { j, j, j + 1, j - 1 };
        for (int n = 0; n < 4; ++n)
            if (in.insert(key(ni[n], nj[n])).second && f.elevation(dirAt(ni[n], nj[n])) < out.level - 0.05f) st.push_back({ ni[n], nj[n] });
    }
    out.depth = out.cells ? out.level - lowest : 0.0f;
    out.carve = highSeed - (out.level - 0.3f); // how far the shore rule would dig the lake's highest cell centre
    return out;
}

void Stats(const char* what, std::vector<float> v) {
    if (v.empty()) { printf("LAKELOW dist %s: none\n", what); return; }
    std::sort(v.begin(), v.end());
    printf("LAKELOW dist %s: n %zu, median %.2f, p90 %.2f, max %.2f\n", what, v.size(), v[v.size() / 2], v[std::min(v.size() - 1, v.size() * 9 / 10)], v.back());
}

struct Job {
    std::thread th;
    std::atomic<bool> done{ false };
};
std::unique_ptr<Job> gJob;

void Measure(const PlanetField* f, Vector3 spawn) {
    const float step = getenv("LAKE_STEP") ? (float)atof(getenv("LAKE_STEP")) : 4.0f;
    const RiverNetwork* net = f->rivers();
    const PlanetErosion* ero = f->diagErosion();
    const float R = f->radius;
    auto arc = [&](Vector3 d) { return acosf(std::clamp(Vector3DotProduct(spawn, d), -1.0f, 1.0f)) * R; };
    printf("LAKEFIX spawn %.7f %.7f %.7f\n", spawn.x, spawn.y, spawn.z);
    if (!getenv("RAYLIBGAME_OPEN_WATER")) { // every lake cell against the network without the fix
        setenv("RAYLIBGAME_OPEN_WATER", "0", 1);
        const auto t0 = std::chrono::steady_clock::now();
        const std::unique_ptr<RiverNetwork> old = f->diagBuildRivers();
        const auto t1 = std::chrono::steady_clock::now();
        unsetenv("RAYLIBGAME_OPEN_WATER");
        const std::unique_ptr<RiverNetwork> now = f->diagBuildRivers();
        const auto t2 = std::chrono::steady_clock::now();
        printf("LAKEFIX build s: without %.2f, with %.2f\n", std::chrono::duration<float>(t1 - t0).count(), std::chrono::duration<float>(t2 - t1).count());
        int cells = 0, changed = 0, gone = 0, raised = 0, within = 0; float nearest = 1e30f;
        std::unordered_set<int> lakesChanged, outletChanged, big;
        const std::vector<char> outl = old->diagLakeOutlets();
        for (const auto& [g, id] : old->lakeCellMap()) {
            ++cells;
            const float a = old->lakeInfo(id).level;
            const auto it = now->lakeCellMap().find(g);
            const float b = it == now->lakeCellMap().end() ? -1e30f : now->lakeInfo(it->second).level;
            if (b == a) continue;
            ++changed; if (b < -1e29f) ++gone; if (b > a) ++raised;
            lakesChanged.insert(id); if (outl[id]) outletChanged.insert(id);
            const float d = arc(ero->flowDir(g)); nearest = std::min(nearest, d); if (d <= 1000.0f) ++within;
        }
        for (const OpenChange& c : now->openChanges()) if (arc(c.dir) < 1000.0f) ++within;
        printf("LAKEFIX cells %d changed %d gone %d raised %d; lakes changed %zu (with a river outlet %zu) of %d -> %d; changed within 1 km %d, nearest %.0f m; river links same %d\n",
               cells, changed, gone, raised, lakesChanged.size(), outletChanged.size(), old->lakeCount(), now->lakeCount(), within, nearest, (int)(old->diagLinkHash() == now->diagLinkHash()));
        printf("LAKEFIX content built %016llx in use %016llx\n", (unsigned long long)now->contentHash(), (unsigned long long)net->contentHash());
        std::vector<float> dig; // how far the shore rule digs under a changed lake's new level, at its cells' centres
        std::unordered_map<int, float> most;
        for (const auto& [g, id] : now->lakeCellMap()) {
            const auto it = old->lakeCellMap().find(g);
            if (it == old->lakeCellMap().end()) continue;
            const float a = old->lakeInfo(it->second).level, b = now->lakeInfo(id).level;
            if (!(b < a)) continue;
            const float n = f->elevationBase(ero->flowDir(g));
            float& m = most[id];
            m = std::max(m, std::min(n, a - 0.3f) - (b - 0.3f));
        }
        for (const auto& [id, m] : most) dig.push_back(m);
        std::sort(dig.begin(), dig.end());
        if (!dig.empty()) printf("LAKEFIX extra dig per lowered lake m: n %zu, median %.2f, p90 %.2f, max %.2f; over 5 m: %d\n", dig.size(), dig[dig.size() / 2], dig[dig.size() * 9 / 10], dig.back(), (int)(dig.end() - std::upper_bound(dig.begin(), dig.end(), 5.0f)));
        std::vector<OpenChange> ch = now->openChanges();
        std::sort(ch.begin(), ch.end(), [](const OpenChange& a, const OpenChange& b) { return a.from - a.to > b.from - b.to; });
        int shown = 0;
        for (const OpenChange& c : ch) if (!c.pond && shown < 30) { ++shown; printf("LAKEFIX change lake dir %.7f %.7f %.7f from %.2f to %.2f dropped %d dist %.0f\n", c.dir.x, c.dir.y, c.dir.z, c.from, c.to, (int)c.dropped, arc(c.dir)); }
    }
    std::vector<Body> bodies(net->lakeCount());
    const std::vector<char> outlets = net->diagLakeOutlets();
    for (int i = 0; i < net->lakeCount(); ++i) {
        const RiverNetwork::LakeInfo& li = net->lakeInfo(i);
        Body& b = bodies[i];
        b.id = i; b.dir = li.dir; b.level = li.level; b.outlet = outlets[i] != 0;
        b.distNear = 1e30f;
    }
    for (const auto& c : net->lakeCellMap()) {
        Body& b = bodies[c.second];
        const Vector3 d = ero->flowDir(c.first);
        b.seeds.push_back(d);
        b.distNear = std::min(b.distNear, arc(d));
    }
    std::unordered_set<uint64_t> pondSeen;
    int bakePonds = (int)ero->ponds().size();
    for (int i = 0; i < bakePonds; ++i) {
        const PlanetErosion::Pond& p = ero->ponds()[i];
        const PlanetField::WaterSource ws = f->waterSourceAt(p.dir);
        if (ws.kind != 3 || !pondSeen.insert(ws.pond).second) continue;
        Body b;
        b.pond = true; b.id = i; b.pondId = ws.pond; b.dir = ws.pondDir; b.level = ws.level;
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(b.dir, fabsf(b.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, b.dir);
        b.seeds.push_back(b.dir);
        for (int k = 0; k < 8; ++k)
            for (float q : { 0.33f, 0.66f })
                b.seeds.push_back(Vector3Normalize(Vector3Add(b.dir, Vector3Scale(Vector3Add(Vector3Scale(t1, cosf(k * PI / 4)), Vector3Scale(t2, sinf(k * PI / 4))), q * ws.pondR / R))));
        b.distNear = std::max(0.0f, arc(b.dir) - ws.pondR);
        bodies.push_back(std::move(b));
    }
    printf("LAKEDIAG setup: step %.1f m, dry reach %.0f m, lake records %d (lake bake cells %d), bake ponds %d, kept ponds %d, planet radius %.0f m, spill env '%s'\n",
           step, kDryReach, net->lakeCount(), (int)net->lakeCellMap().size(), bakePonds, (int)pondSeen.size(), R,
           getenv("RAYLIBGAME_LAKE_SPILL") ? getenv("RAYLIBGAME_LAKE_SPILL") : "");
    fflush(stdout);
    std::atomic<size_t> next{ 0 };
    std::vector<std::thread> pool;
    for (int t = 0; t < 6; ++t) pool.emplace_back([&] {
        for (size_t i; (i = next++) < bodies.size();) {
            Body& b = bodies[i];
            b.distCentre = arc(b.dir);
            const Flood raw = Run(*f, b, step, -1.0f);
            b.drop[0] = b.drop[1] = b.drop[2] = raw.drop;
            b.dryVol = raw.dryVol; b.budgetHit = raw.budgetHit; b.intoLower = raw.intoLower; b.volume = raw.volume; b.cells = raw.cells; b.truncated = raw.truncated;
            if (b.outlet && raw.drop > 0.1f) { b.drop[1] = Run(*f, b, step, 30.0f).drop; b.drop[2] = Run(*f, b, step, 120.0f).drop; }
        }
    });
    for (auto& t : pool) t.join();
    for (const Body& b : bodies)
        if (b.drop[0] > 0.1f)
            printf("LAKEDIAG open %s %d dist %.0f near %.0f level %.2f drop %.2f drop30 %.2f drop120 %.2f vol %.0f outlet %d trunc %d\n",
                   b.pond ? "pond" : "lake", b.id, b.distCentre, b.distNear, b.level, b.drop[0], b.drop[1], b.drop[2], b.volume, (int)b.outlet, (int)b.truncated);
    for (int area = 0; area < 2; ++area)
        for (int pond = 0; pond < 2; ++pond) {
            int total = 0, dry = 0, withOutlet = 0, trunc = 0;
            int n[4][3] = {};
            for (const Body& b : bodies) {
                if ((int)b.pond != pond || (area && b.distNear > 1000.0f)) continue;
                ++total;
                if (b.cells == 0) ++dry;
                if (b.outlet) ++withOutlet;
                if (b.truncated) ++trunc;
                const float t[3] = { 0.1f, 0.5f, 2.0f };
                for (int k = 0; k < 3; ++k) {
                    for (int v = 0; v < 3; ++v) if (b.drop[v] > t[k]) ++n[v][k];
                    if (!b.outlet && b.drop[0] > t[k]) ++n[3][k];
                }
            }
            printf("LAKEDIAG sum %s %s: total %d, no wet seed %d, with river outlet %d, truncated %d; open >0.1/0.5/2 m: raw %d/%d/%d, corridor30 %d/%d/%d, corridor120 %d/%d/%d, no-outlet-only %d/%d/%d\n",
                   area ? "within1km" : "all", pond ? "pond" : "lake", total, dry, withOutlet, trunc,
                   n[0][0], n[0][1], n[0][2], n[1][0], n[1][1], n[1][2], n[2][0], n[2][1], n[2][2], n[3][0], n[3][1], n[3][2]);
        }
    for (int pond = 0; pond < 2; ++pond) {
        int total = 0, open = 0, far = 0, big = 0, lower = 0, drains = 0, spreads = 0, within = 0;
        for (const Body& b : bodies) {
            if ((int)b.pond != pond) continue;
            ++total;
            if (b.outlet) continue;
            // drains: the dry ground under the level runs on past the reach, holds more than half the lake's water, or runs into lower water
            const bool d = b.budgetHit || b.intoLower || b.dryVol > 0.5 * b.volume;
            if (b.drop[0] > 0.5f) { ++open; if (b.budgetHit) ++far; if (b.dryVol > 0.5 * b.volume) ++big; if (b.intoLower) ++lower; }
            if (d && b.drop[0] > 0.5f) { ++drains; if (b.distNear <= 1000.0f) ++within; }
            else if (b.drop[0] > 0.5f) ++spreads;
        }
        printf("LAKERE sum %s: total %d, no-outlet open>0.5 (sea branch removed) %d = drains %d (past reach %d, hollow>half lake %d, into lower water %d) + only spreads in a closed hollow %d; drains within 1 km %d\n",
               pond ? "pond" : "lake", total, open, drains, far, big, lower, spreads, within);
    }
    for (const Body& b : bodies)
        if (!b.pond && (b.id == 1166 || b.id == 1108 || b.id == 1089))
            printf("LAKERE body %d outlet %d drop %.2f vol %.0f dryvol %.0f budget %d lower %d\n", b.id, (int)b.outlet, b.drop[0], b.volume, b.dryVol, (int)b.budgetHit, (int)b.intoLower);
    fflush(stdout);

    // ---- the planned fix, measured ----
    std::vector<size_t> open;
    for (size_t i = 0; i < bodies.size(); ++i) {
        const Body& b = bodies[i];
        if (!b.outlet && b.drop[0] > 0.5f && (b.budgetHit || b.intoLower || b.dryVol > 0.5 * b.volume)) open.push_back(i);
    }
    std::vector<Spill> sp(open.size());
    std::atomic<size_t> nx{ 0 };
    std::vector<std::thread> pool2;
    for (int t = 0; t < 6; ++t) pool2.emplace_back([&] { for (size_t k; (k = nx++) < open.size();) sp[k] = Lower(*f, bodies[open[k]], step); });
    for (auto& t : pool2) t.join();
    { int shown = 0;
      for (size_t k = 0; k < open.size() && shown < 25; k += 1 + open.size() / 30) {
          const Body& b = bodies[open[k]];
          printf("LAKEOPEN %s %d level %.2f spill %.2f drop %.2f lower %d budget %d dryvol %.0f vol %.0f dir %.7f %.7f %.7f\n", b.pond ? "pond" : "lake", b.id, b.level, sp[k].level, b.drop[0], (int)b.intoLower, (int)b.budgetHit, b.dryVol, b.volume, b.dir.x, b.dir.y, b.dir.z);
          ++shown;
      } }
    const std::vector<RiverNetwork::LakeDeps> deps = net->diagLakeDeps();
    constexpr float kLakeDepth = 1.5f; // the bake-native network's lake filter (rivers.cpp ~794, voxel.cpp riverParams)
    for (int pond = 0; pond < 2; ++pond) {
        int total = 0, held = 0, vanish = 0, vanishThin = 0, drops = 0, within = 0;
        double oldAll = 0, oldDrop = 0, newDrop = 0;
        std::vector<float> dropKept, dropAll, ratio, carve, levels;
        for (size_t k = 0; k < open.size(); ++k) {
            const Body& b = bodies[open[k]];
            const Spill& s = sp[k];
            if ((int)b.pond != pond) continue;
            ++total;
            oldAll += (double)b.cells;
            if (s.level >= b.level) { ++held; continue; }
            if (b.distNear <= 1000.0f) ++within;
            dropAll.push_back(b.level - s.level);
            carve.push_back(s.carve);
            if (s.depth <= 0.3f) ++vanishThin;
            if (s.depth <= kLakeDepth || s.level <= 1.0f) { ++vanish; continue; }
            ++drops;
            dropKept.push_back(b.level - s.level);
            oldDrop += (double)b.cells; newDrop += (double)s.cells;
            ratio.push_back((float)s.cells / (float)std::max(1L, b.cells));
        }
        const char* kind = pond ? "pond" : "lake";
        printf("LAKELOW sum %s: open %d = vanish %d (depth left <= %.1f; <= 0.3: %d) + drop %d + rim holds the level %d; within 1 km of spawn %d; area of the dropped kept %.0f%% (%.0f -> %.0f m^2), of all open %.0f%%\n",
               kind, total, vanish, kLakeDepth, vanishThin, drops, held, within, oldDrop > 0 ? 100.0 * newDrop / oldDrop : 0.0, oldDrop * step * step, newDrop * step * step,
               oldAll > 0 ? 100.0 * newDrop / oldAll : 0.0);
        Stats(TextFormat("%s drop m (kept)", kind), dropKept);
        Stats(TextFormat("%s drop m (all changed)", kind), dropAll);
        Stats(TextFormat("%s area kept share (kept)", kind), ratio);
        Stats(TextFormat("%s shore-rule dig m at the highest lake cell", kind), carve);
    }
    {
        int changed = 0, inside = 0, inflow = 0, inflowV = 0, falls = 0, upFalls = 0, held = 0, heldLakes = 0, links = 0;
        long upstream = 0, nearFalls = 0;
        float nearest = 1e30f;
        for (size_t k = 0; k < open.size(); ++k) {
            const Body& b = bodies[open[k]];
            if (b.pond || sp[k].level >= b.level) continue;
            ++changed;
            const RiverNetwork::LakeDeps& d = deps[b.id];
            if (d.inside) ++inside;
            if (d.inflows) { ++inflow; if (sp[k].depth <= kLakeDepth || sp[k].level <= 1.0f) ++inflowV; }
            links += d.inflows; falls += d.inflowFalls; upFalls += d.upFalls; upstream += d.upstream; held += d.held;
            if (d.held) ++heldLakes;
            for (int c : d.changedCells) nearest = std::min(nearest, arc(ero->flowDir(c)));
            const RiverNetwork::LakeInfo& li = net->lakeInfo(b.id);
            net->forEachFallNear(li.dir, li.r + 100.0f, [&](const RiverNetwork::Fall&) { ++nearFalls; });
        }
        printf("LAKELOW deps: changed lakes %d; with river nodes inside %d; with rivers flowing in %d (of them vanishing %d), %d inflow links, %ld upstream nodes, %d at the lake's level (in %d lakes; nearest %.0f m from spawn); inflow links with a fall %d, falls upstream %d, falls within 100 m of the lake %ld\n",
               changed, inside, inflow, inflowV, links, upstream, held, heldLakes, nearest, falls, upFalls, nearFalls);
        float nb = 1e30f;
        for (size_t k = 0; k < open.size(); ++k) if (sp[k].level < bodies[open[k]].level) nb = std::min(nb, bodies[open[k]].distNear);
        printf("LAKELOW nearest changed body to spawn %.0f m\n", nb);
    }
    fflush(stdout);
}
} // namespace

SCENARIO("diag/lake-open-count") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 800.0;
    s.step("flood every lake and pond", 780.0, [](ScenarioCtx& c) {
        c.waitingForWall("the flood of every lake");
        if (!gJob) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            if (!c.field || !c.field->rivers() || !c.field->diagErosion()) { c.fail("no planet field or bake"); return true; }
            const Vector3 spawn = Vector3Normalize(c.body->toLocalD(player.position).toFloat());
            gJob = std::make_unique<Job>();
            const PlanetField* f = c.field;
            gJob->th = std::thread([f, spawn] { Measure(f, spawn); gJob->done = true; });
        }
        if (!gJob->done) return false;
        gJob->th.join();
        return true;
    });
}
