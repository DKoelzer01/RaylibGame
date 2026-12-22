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
#include <set>
#include <thread>
#include <tuple>
#include <vector>

namespace {
constexpr float kRadiusM = 50.0f;   // triangles this far (along the ground) from the site's centre
constexpr float kWallCos = 0.55f;   // player.h walkableCos: steeper is a wall
constexpr size_t kMaxSamples = 4000;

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

// Signed distance from a drawn point to the collision surface along u (unit, toward the air). Positive: the point is
// inside the collision ground (collision stands proud of the drawn surface). Negative: the drawn surface is proud.
float Gap(const PlanetField& f, Vector3 p, Vector3 u, float cap) {
    auto solid = [&](float t) { return f.density(Vector3Add(p, Vector3Scale(u, t)), nullptr) >= ISO_LEVEL; };
    const bool s0 = solid(0.0f);
    const float sg = s0 ? 1.0f : -1.0f;
    float lo = 0.0f;
    for (float t = 0.1f; t <= cap; t += 0.1f) {
        if (solid(sg * t) != s0) {
            float hi = t;
            for (int i = 0; i < 6; ++i) { const float m = 0.5f * (lo + hi); (solid(sg * m) == s0 ? lo : hi) = m; }
            return sg * hi;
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

void Site(const PlanetField& f, const char* name, Vector3 mid) {
    const float R = f.radius;
    const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(mid, fabsf(mid.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 e2 = Vector3CrossProduct(mid, e1);
    const float size = kVoxelSize * (float)CHUNK_SIZE;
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
    std::vector<std::pair<size_t, NodeKey>> ranked;
    ChunkMeshData m;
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
    const char* tag[3] = { "drawn", "point-fp1", "point-fp0" };
    for (int variant = 0; variant < 3; variant += 2) {
        std::vector<Sample> wall, walk;
        for (size_t i = 0; i < used; ++i) { Mesh(f, ranked[i].second, variant, m); collect(m, wall, walk); }
        Stat wn, wh, wv, gv;
        // What the far-off points are: how deep under the point ground, the lattice height against the exact one, footprint.
        int far = 0, deep = 0, shown = 0;
        std::vector<float> latErr, fpErr, depths;
        for (size_t i = 0; i < wall.size(); i += std::max<size_t>(1, wall.size() / kMaxSamples)) {
            const Sample& s = wall[i];
            const float d = Vector3Length(s.p);
            const Vector3 up = s.p * (1.0f / d);
            const float e0 = f.elevation(up, 0.0f), depth = e0 - (d - R);
            const bool isFar = fabsf(Gap(f, s.p, s.n, 8.0f)) >= 8.0f;
            depths.push_back(depth);
            deep += depth > 20.0f;
            latErr.push_back(fabsf(f.elevation(up, 1.0f) - e0));
            if (!isFar) continue;
            ++far;
            fpErr.push_back(depth);
            if (variant == 0 && shown++ < 8) {
                PlanetField::BlockGrid g;
                const float size1 = (float)CHUNK_SIZE;
                const NodeKey key{ 0, (int)floorf(s.p.x / size1), (int)floorf(s.p.y / size1), (int)floorf(s.p.z / size1) };
                const ChunkBlock b = ChunkBlockOf(key);
                float lat = 0.0f; PlanetField::Column3D col;
                const bool ok = f.prepareBlock(b.origin, b.stride, b.E, b.footprint, g) && f.gridSurface(g, s.p, lat, col);
                printf("meshgap: %s FAR depth %.1f alt %.1f exact %.1f exact-fp1 %.1f lattice %.1f (%d) up.n %.2f density along n at 0/0.5/2/8 m: %.2f %.2f %.2f %.2f\n",
                       name, depth, d - R, e0, f.elevation(up, 1.0f), lat, (int)ok, Vector3DotProduct(up, s.n),
                       f.density(s.p, nullptr), f.density(s.p + s.n * 0.5f, nullptr), f.density(s.p + s.n * 2.0f, nullptr), f.density(s.p + s.n * 8.0f, nullptr));
            }
        }
        auto q = [](std::vector<float>& v, float at) { if (v.empty()) return 0.0f; std::sort(v.begin(), v.end()); return v[(size_t)(at * (v.size() - 1))]; };
        printf("meshgap: %s %s wall points: depth under ground p5/50/95 %.1f %.1f %.1f, %d over 20 m deep | %d of %zu without collision surface in 8 m, their depth p5/50/95 %.1f %.1f %.1f | |elev fp1 - fp0| p50 %.3f p99 %.2f\n",
               name, tag[variant], q(depths, 0.05f), q(depths, 0.5f), q(depths, 0.95f), deep, far, depths.size(), q(fpErr, 0.05f), q(fpErr, 0.5f), q(fpErr, 0.95f), q(latErr, 0.5f), q(latErr, 0.99f));
        for (size_t i = 0; i < wall.size(); i += std::max<size_t>(1, wall.size() / kMaxSamples)) {
            const Sample& s = wall[i];
            const Vector3 up = Vector3Normalize(s.p);
            const Vector3 flat = Vector3Normalize(s.n - up * Vector3DotProduct(s.n, up));
            wn.add(Gap(f, s.p, s.n, 8.0f), 8.0f);
            wh.add(Gap(f, s.p, flat, 8.0f), 8.0f);
            wv.add(Gap(f, s.p, up, 16.0f), 16.0f);
        }
        for (size_t i = 0; i < walk.size(); i += std::max<size_t>(1, walk.size() / kMaxSamples)) gv.add(Gap(f, walk[i].p, Vector3Normalize(walk[i].p), 16.0f), 16.0f);
        wn.print(name, tag[variant], "wall normal");
        wh.print(name, tag[variant], "wall horizontal");
        wv.print(name, tag[variant], "wall vertical");
        gv.print(name, tag[variant], "walkable vertical");
        fflush(stdout);
    }
}

// A dry cliff with no river within 400 m: the steepest of a fixed spread of directions (10 m across).
Vector3 PlainCliff(const PlanetField& f, const RiverNetwork& net) {
    const float R = f.radius;
    Vector3 best{ 0, 1, 0 };
    float most = 0;
    for (int i = 0; i < 60000; ++i) {
        const float y = 1.0f - 2.0f * (i + 0.5f) / 60000.0f, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
        const Vector3 d = { r * cosf(a), y, r * sinf(a) };
        const float h = f.elevation(d, 8.0f);
        if (h < 20.0f) continue;
        const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 e2 = Vector3CrossProduct(d, e1);
        auto at = [&](Vector3 o) { return f.elevation(Vector3Normalize(d + o * (5.0f / R)), 0.0f); };
        const float g = hypotf(at(e1) - at(Vector3Negate(e1)), at(e2) - at(Vector3Negate(e2)));
        if (g <= most || net.nearest(d, 400.0f).found) continue;
        most = g; best = d;
    }
    printf("meshgap: plain cliff: %.1f m rise across 10 m\n", most);
    return best;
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
        std::vector<std::thread> pool;
        pool.emplace_back([&] { Site(f, "gorge1", dir(-12.32605f, 7.49674f)); });
        pool.emplace_back([&] { Site(f, "gorge2", dir(-71.99355f, 139.10808f)); });
        pool.emplace_back([&] { Site(f, "gorge3", dir(12.51559f, -1.12695f)); });
        pool.emplace_back([&] { Site(f, "cliff", PlainCliff(f, *net)); });
        for (auto& t : pool) t.join();
        return true;
    });
}
