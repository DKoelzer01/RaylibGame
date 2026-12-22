// Measurement, not for staging: how far the drawn terrain mesh lies from the ground the player collides with, at three
// gorge walls (seed 42) and one cliff with no river near. The mesh is built level 0 as a chunk build makes it; collision is
// DensityField::density at footprint 0 (Player::collideBody through Planetoid::densityAt).
// Three meshes separate the causes: "drawn" (the real one: 1 m height lattice, footprint 1), "point-fp1" (density per sample,
// footprint 1: no lattice) and "point-fp0" (the collision density per sample: only the 1 m voxels and marching cubes).
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <random>
#include <set>
#include <thread>
#include <tuple>
#include <vector>

extern bool gMeasureLatticeOff;

namespace {
constexpr float kRadiusM = 50.0f;   // triangles this far (along the ground) from the site's centre
constexpr float kWallCos = 0.55f;   // player.h walkableCos: steeper is a wall
constexpr size_t kMaxSamples = 1500;

struct Sample { Vector3 p, n; };
struct Stat {
    std::vector<float> v; int capped = 0;
    void add(float g, float cap) { if (fabsf(g) >= cap) ++capped; v.push_back(g); }
    void print(const char* site, const char* mesh, const char* what) const {
        if (v.empty()) { printf("meshgap: %s %s %s: no samples\n", site, mesh, what); return; }
        std::vector<float> a; int proud = 0, sunk = 0, o25 = 0, o50 = 0;
        float maxProud = 0, maxSunk = 0;
        for (float g : v) {
            a.push_back(fabsf(g));
            proud += g > 0.1f; sunk += g < -0.1f; o25 += fabsf(g) > 0.25f; o50 += fabsf(g) > 0.5f;
            maxProud = std::max(maxProud, g); maxSunk = std::max(maxSunk, -g);
        }
        std::sort(a.begin(), a.end());
        const float n = (float)v.size();
        printf("meshgap: %s %s %s: n %zu median %.3f p95 %.2f p99 %.2f max %.2f | >0.25m %.1f%% >0.5m %.1f%% | rock drawn but not solid (>0.1m) %.1f%% max %.2f | solid beyond drawn (>0.1m) %.1f%% max %.2f | capped %d\n",
               site, mesh, what, v.size(), a[a.size() / 2], a[a.size() * 95 / 100], a[a.size() * 99 / 100], a.back(), 100 * o25 / n, 100 * o50 / n,
               100 * sunk / n, maxSunk, 100 * proud / n, maxProud, capped);
    }
};

// Distance from a drawn point to the nearest collision surface along any of the lines u[0..n) (both ways). Positive: the
// point is inside the collision ground (rock is solid beyond what is drawn). Negative: the drawn surface stands proud.
float Gap(const PlanetField& f, Vector3 p, const Vector3* u, int n, float cap) {
    const bool s0 = f.density(p, nullptr) >= ISO_LEVEL;
    const float sg = s0 ? 1.0f : -1.0f;
    float lo = 0.0f;
    for (float t = 0.1f; t <= cap; t += t < 1.5f ? 0.1f : 0.3f) {
        for (int k = 0; k < 2 * n; ++k) {
            const Vector3 d = u[k / 2] * (k & 1 ? -1.0f : 1.0f);
            auto solid = [&](float x) { return f.density(p + d * x, nullptr) >= ISO_LEVEL; };
            if (solid(t) == s0) continue;
            float a = lo, b = t;
            for (int i = 0; i < 6; ++i) { const float m = 0.5f * (a + b); (solid(m) == s0 ? a : b) = m; }
            return sg * b;
        }
        lo = t;
    }
    return sg * cap;
}

// variant 0: the drawn mesh; 1: per-sample density at footprint 1; 2: per-sample at footprint 0.
void Mesh(const PlanetField& f, NodeKey key, int variant, ChunkMeshData& out) {
    static const TerrainDeltas none;
    out = ChunkMeshData{};
    out.key = key;
    if (variant == 0) { BuildChunkMesh(f, none, out); return; }
    const ChunkBlock b = ChunkBlockOf(key);
    std::vector<float> base((size_t)b.E * b.E * b.E);
    size_t i = 0;
    for (int z = 0; z < b.E; ++z)
        for (int y = 0; y < b.E; ++y)
            for (int x = 0; x < b.E; ++x, ++i)
                base[i] = f.density(Vector3Add(b.origin, { x * b.stride, y * b.stride, z * b.stride }), nullptr, variant == 1 ? b.footprint : 0.0f);
    BuildChunkMeshFromBase(f, none, out, base.data(), 0.0f, nullptr);
}

void Site(const PlanetField& f, const char* name, Vector3 mid, std::vector<NodeKey>& ranks, int phase) {
    const float R = f.radius;
    const float size = kVoxelSize * (float)CHUNK_SIZE;
    // The chunks with the most wall triangles in the drawn mesh: all variants are measured on these same ones.
    auto collect = [&](const ChunkMeshData& m, std::vector<Sample>& wall, std::vector<Sample>& walk) {
        const Vector3 org = m.key.origin();
        for (size_t t = 0; t + 2 < m.indices.size(); t += 3) {
            Vector3 v[3];
            for (int k = 0; k < 3; ++k) { const int i = m.indices[t + k]; v[k] = { m.positions[i * 3], m.positions[i * 3 + 1], m.positions[i * 3 + 2] }; }
            const Vector3 c = (v[0] + v[1] + v[2]) * (1.0f / 3.0f);
            if (c.x < 0 || c.y < 0 || c.z < 0 || c.x >= size || c.y >= size || c.z >= size) continue; // the overlap: the neighbour's
            const Vector3 p = org + c;
            const Vector3 up = Vector3Normalize(p);
            if (Vector3Distance(up, mid) * R > kRadiusM) continue;
            Vector3 n = Vector3Normalize(Vector3CrossProduct(v[1] - v[0], v[2] - v[0]));
            const int i0 = m.indices[t];
            if (Vector3DotProduct(n, { m.normals[i0 * 3], m.normals[i0 * 3 + 1], m.normals[i0 * 3 + 2] }) < 0) n = Vector3Negate(n);
            const float cs = Vector3DotProduct(n, up);
            if (cs < -0.2f) continue; // ceilings
            (cs < kWallCos ? wall : walk).push_back({ p, n });
        }
    };
    ChunkMeshData m;
    if (ranks.empty()) {
    const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(mid, fabsf(mid.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 e2 = Vector3CrossProduct(mid, e1);
    std::set<std::tuple<int, int, int>> keys;
    float lo = 1e30f, hi = -1e30f;
    for (float x = -kRadiusM; x <= kRadiusM; x += 2.0f)
        for (float y = -kRadiusM; y <= kRadiusM; y += 2.0f) {
            if (x * x + y * y > kRadiusM * kRadiusM) continue;
            const Vector3 d = Vector3Normalize(mid + e1 * (x / R) + e2 * (y / R));
            float a = 1e30f, b = -1e30f; // this column and its neighbours: a wall spans the heights between them
            for (Vector3 o : { Vector3{ 0, 0, 0 }, e1, Vector3Negate(e1), e2, Vector3Negate(e2) }) {
                const float h = f.elevation(Vector3Normalize(d + o * (2.0f / R)), 0.0f);
                a = std::min(a, h); b = std::max(b, h);
            }
            lo = std::min(lo, a); hi = std::max(hi, b);
            for (float h = a - 6.0f; h <= b + 6.0f; h += 2.0f) {
                const Vector3 p = d * (R + h);
                keys.insert({ (int)floorf(p.x / size), (int)floorf(p.y / size), (int)floorf(p.z / size) });
            }
        }
    printf("meshgap: %s centre lat %.5f lon %.5f, ground %.1f..%.1f m within %.0f m, %zu chunks\n", name, asinf(mid.y) * RAD2DEG,
           atan2f(mid.z, mid.x) * RAD2DEG, lo, hi, kRadiusM, keys.size());
    fflush(stdout);

    std::vector<std::pair<size_t, NodeKey>> ranked;
    for (const auto& k : keys) {
        const NodeKey key{ 0, std::get<0>(k), std::get<1>(k), std::get<2>(k) };
        Mesh(f, key, 0, m);
        std::vector<Sample> wall, walk;
        collect(m, wall, walk);
        if (!wall.empty()) ranked.push_back({ wall.size(), key });
    }
    std::stable_sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    size_t total = 0;
    for (const auto& r : ranked) total += r.first;
    const size_t used = std::min<size_t>(ranked.size(), 24);
    printf("meshgap: %s %zu chunks with wall triangles (%zu triangles), measuring the %zu fullest\n", name, ranked.size(), total, used);
    for (size_t i = 0; i < used; ++i) ranks.push_back(ranked[i].second);
    }
    const size_t used = ranks.size();
    const char* tag[3] = { phase == 0 ? "before" : "after", "", "control" };
    for (int variant = 0; variant < (phase == 0 ? 3 : 1); variant += 2) {
        std::vector<Sample> wall, walk;
        for (size_t i = 0; i < used; ++i) { Mesh(f, ranks[i], variant, m); collect(m, wall, walk); }
        Stat wn, wh, wv, gv, gn;
        std::vector<float> farDepth;
        for (size_t i = 0; i < wall.size(); i += std::max<size_t>(1, wall.size() / kMaxSamples)) {
            const Sample& s = wall[i];
            const Vector3 up = Vector3Normalize(s.p);
            const Vector3 flat = Vector3Normalize(s.n - up * Vector3DotProduct(s.n, up));
            const Vector3 side = Vector3CrossProduct(up, flat);
            const Vector3 any[7] = { s.n, flat, side, up, Vector3Normalize(flat + up), Vector3Normalize(flat - up), Vector3Normalize(flat + side) };
            const float g = Gap(f, s.p, any, 7, 8.0f);
            wn.add(g, 8.0f);
            wh.add(Gap(f, s.p, &flat, 1, 8.0f), 8.0f);
            wv.add(Gap(f, s.p, &up, 1, 16.0f), 16.0f);
            if (fabsf(g) >= 8.0f) farDepth.push_back(f.elevation(up, 0.0f) - (Vector3Length(s.p) - R));
        }
        for (size_t i = 0; i < walk.size(); i += std::max<size_t>(1, walk.size() / kMaxSamples)) {
            const Vector3 up = Vector3Normalize(walk[i].p);
            gv.add(Gap(f, walk[i].p, &up, 1, 16.0f), 16.0f);
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 t2 = Vector3CrossProduct(up, t1);
            const Vector3 any[7] = { walk[i].n, up, t1, t2, Vector3Normalize(t1 + up), Vector3Normalize(t1 - up), Vector3Normalize(t2 + up) };
            gn.add(Gap(f, walk[i].p, any, 7, 8.0f), 8.0f);
        }
        std::sort(farDepth.begin(), farDepth.end());
        if (!farDepth.empty())
            printf("meshgap: %s %s %zu wall points with no collision surface within 8 m in any direction; depth under the point ground min/median/max %.1f %.1f %.1f\n",
                   name, tag[variant], farDepth.size(), farDepth.front(), farDepth[farDepth.size() / 2], farDepth.back());
        wn.print(name, tag[variant], "wall nearest");
        wh.print(name, tag[variant], "wall horizontal");
        wv.print(name, tag[variant], "wall vertical");
        gv.print(name, tag[variant], "walkable vertical");
        gn.print(name, tag[variant], "walkable nearest");
        fflush(stdout);
    }
}

// An ordinary dry cliff: the first of a fixed spread of directions that rises 18..25 m across 10 m (61..68 deg), no river
// within 400 m.
Vector3 PlainCliff(const PlanetField& f, const RiverNetwork& net) {
    const float R = f.radius;
    for (int i = 0; i < 200000; ++i) {
        const int j = (int)((long long)i * 7919 % 200000); // spread over the latitudes from the start
        const float y = 1.0f - 2.0f * (j + 0.5f) / 200000.0f, r = sqrtf(1.0f - y * y), a = 2.39996323f * j;
        const Vector3 d = { r * cosf(a), y, r * sinf(a) };
        const float h = f.elevation(d, 8.0f);
        if (h < 20.0f) continue;
        const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 e2 = Vector3CrossProduct(d, e1);
        auto at = [&](Vector3 o) { return f.elevation(Vector3Normalize(d + o * (5.0f / R)), 0.0f); };
        const float g = hypotf(at(e1) - at(Vector3Negate(e1)), at(e2) - at(Vector3Negate(e2)));
        if (g < 18.0f || g > 25.0f || net.nearest(d, 400.0f).found) continue;
        printf("meshgap: plain cliff: %.1f m rise across 10 m\n", g);
        return d;
    }
    return { 0, 1, 0 };
}
void Cost(const PlanetField& f, const char* when, unsigned seed, float lat) {
    const float R = f.radius;
    const Vector3 home = { cosf(lat * DEG2RAD), sinf(lat * DEG2RAD), 0.0f };
    const Vector3 t1 = { 0, 0, 1 }, t2 = Vector3CrossProduct(t1, home);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> u(-1.0f, 1.0f);
    std::vector<Vector3> walk, cold;
    float surf = 0.0f;
    for (int k = 0; k < 20000; ++k) { // a body walking: 8 samples a step, 5 cm steps
        const Vector3 d = Vector3Normalize(home + t1 * ((k / 8) * 0.05f / R));
        if (k % 8 == 0) surf = f.elevation(d, 0.0f);
        walk.push_back(d * (R + surf + 0.2f * (float)(k % 8) - 0.3f));
    }
    for (int k = 0; k < 20000; ++k) {
        const Vector3 d = Vector3Normalize(home + t1 * (3000.0f * u(rng) / R) + t2 * (3000.0f * u(rng) / R));
        cold.push_back(d * (R + f.elevation(d, 0.0f) + 2.0f * u(rng)));
    }
    for (int pass = 0; pass < 2; ++pass) {
        const std::vector<Vector3>& pts = pass ? cold : walk;
        volatile float sink = 0.0f;
        const bool off = gMeasureLatticeOff; // warm the cave cells first, untimed and with no lattice node built
        gMeasureLatticeOff = true;
        for (const Vector3& p : pts) sink = sink + f.density(p, nullptr);
        gMeasureLatticeOff = off;
        const auto t0 = std::chrono::steady_clock::now();
        for (const Vector3& p : pts) sink = sink + f.density(p, nullptr);
        printf("meshgap: cost %s %s: %.0f ns per collision query\n", when, pass ? "cold (random, 3 km)" : "walking", std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / pts.size());
    }
}
}

SCENARIO("world/mesh-collision-gap") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3000.0;
    s.record = false;
    s.step("measure", 3000.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const PlanetField& f = *c.field;
        auto dir = [](float lat, float lon) {
            return Vector3{ cosf(lat * DEG2RAD) * cosf(lon * DEG2RAD), sinf(lat * DEG2RAD), cosf(lat * DEG2RAD) * sinf(lon * DEG2RAD) };
        };
        const char* sites = getenv("MESHGAP_SITES");
        auto on = [&](char k) { return !sites || strchr(sites, k); };
        std::vector<NodeKey> ranks[4];
        for (int phase = 0; phase < 2; ++phase) {
            gMeasureLatticeOff = phase == 0; // no other thread of ours runs here; the game's own may, scratch only
            Cost(f, phase == 0 ? "before" : "after", 11u, 35.0f);
            std::vector<std::thread> pool;
            if (on('1')) pool.emplace_back([&, phase] { Site(f, "gorge1", dir(-12.32605f, 7.49674f), ranks[0], phase); });
            if (on('2')) pool.emplace_back([&, phase] { Site(f, "gorge2", dir(-71.99355f, 139.10808f), ranks[1], phase); });
            if (on('3')) pool.emplace_back([&, phase] { Site(f, "gorge3", dir(12.51559f, -1.12695f), ranks[2], phase); });
            if (on('4')) pool.emplace_back([&, phase] { Site(f, "cliff", PlainCliff(f, *net), ranks[3], phase); });
            for (auto& t : pool) t.join();
        }
        gMeasureLatticeOff = false;
        return true;
    });
}
