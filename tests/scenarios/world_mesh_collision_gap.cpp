// Measurement, not for staging: how far the drawn terrain mesh lies from the ground the player collides with, at three
// gorge walls (seed 42) and one cliff with no river near. The mesh is built level 0 as a chunk build makes it; collision is
// DensityField::density at footprint 0 (Player::collideBody through Planetoid::densityAt).
// Three meshes separate the causes: "drawn" (the real one: 1 m height lattice, footprint 1), "point-fp1" (density per sample,
// footprint 1: no lattice) and "point-fp0" (the collision density per sample: only the 1 m voxels and marching cubes).
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <deque>
#include <memory>
#include <unordered_set>
#include <set>
#include <thread>
#include <tuple>
#include <vector>

namespace {
constexpr float kRadiusM = 50.0f;   // triangles this far (along the ground) from the site's centre
constexpr float kWallCos = 0.55f;   // player.h walkableCos: steeper is a wall
constexpr size_t kMaxSamples = 1500;

struct Sample { Vector3 p, n; };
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

// The mesher's own level-0 samples (0.25 m), by chunk: the "drawn" density at any sample corner.
struct Drawn {
    const PlanetField& f;
    std::map<std::tuple<int, int, int>, std::unique_ptr<std::vector<float>>> blocks;
    static int fdiv(int a, int b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }
    float corner(int x, int y, int z) {
        const int cx = fdiv(x, CHUNK_SIZE), cy = fdiv(y, CHUNK_SIZE), cz = fdiv(z, CHUNK_SIZE);
        const ChunkBlock b = ChunkBlockOf({ 0, cx, cy, cz });
        auto& u = blocks[{ cx, cy, cz }];
        if (!u) {
            u = std::make_unique<std::vector<float>>((size_t)b.E * b.E * b.E);
            PlanetField::BlockGrid g;
            if (f.prepareBlock(b.origin, b.stride, b.E, b.footprint, g)) f.sampleBlock(b.origin, b.stride, b.E, b.footprint, g, u->data());
        }
        const int lx = x - cx * CHUNK_SIZE + 1, ly = y - cy * CHUNK_SIZE + 1, lz = z - cz * CHUNK_SIZE + 1;
        return (*u)[((size_t)lz * b.E + ly) * b.E + lx];
    }
    float at(Vector3 p) { // trilinear between the mesher's corners, as marching cubes' edges interpolate
        const float fx = p.x / kVoxelSize, fy = p.y / kVoxelSize, fz = p.z / kVoxelSize;
        const int x = (int)floorf(fx), y = (int)floorf(fy), z = (int)floorf(fz);
        const float a = fx - x, b = fy - y, c = fz - z;
        float v = 0;
        for (int k = 0; k < 8; ++k)
            v += corner(x + (k & 1), y + ((k >> 1) & 1), z + (k >> 2)) * ((k & 1) ? a : 1 - a) * ((k & 2) ? b : 1 - b) * ((k & 4) ? c : 1 - c);
        return v;
    }
};

// First solid going down the radial line from altitude hi (NaN: none down to lo).
template <class F> float Top(F&& solid, Vector3 dir, float R, float hi, float lo) {
    for (float h = hi; h >= lo; h -= 0.25f)
        if (solid(dir * (R + h))) return h;
    return NAN;
}

template <class F> void Column(const char* tag, F&& solid, Vector3 dir, float R, float hi, float lo) {
    printf("meshgap:   %s column, altitude runs from %.1f down to %.1f:", tag, hi, lo);
    bool s = solid(dir * (R + hi));
    float from = hi;
    for (float h = hi; h > lo; h -= 0.1f) {
        if (solid(dir * (R + h)) == s) continue;
        printf(" %s %.1f..%.1f", s ? "SOLID" : "air", from, h);
        s = !s; from = h;
    }
    printf(" %s %.1f..%.1f\n", s ? "SOLID" : "air", from, lo);
}

void Hole(const PlanetField& f, Vector3 mid) {
    const float R = f.radius;
    const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(mid, Vector3{ 0, 1, 0 }));
    const Vector3 e2 = Vector3CrossProduct(mid, e1);
    Drawn d{ f, {} };
    auto pointSolid = [&](Vector3 p) { return f.density(p, nullptr) >= ISO_LEVEL; };
    auto drawnSolid = [&](Vector3 p) { return d.at(p) >= ISO_LEVEL; };

    // 1. Fall-through: the ground seen from above, drawn against collision, every 0.5 m within 50 m.
    const int N = 41; // 1 m spacing, 35 m around the centre
    std::vector<float> dt((size_t)N * N, NAN), pt((size_t)N * N, NAN);
    std::vector<Vector3> dirs((size_t)N * N);
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            const float x = (float)(i - 20), y = (float)(j - 20);
            const Vector3 dir = Vector3Normalize(mid + e1 * (x / R) + e2 * (y / R));
            float a = -1e30f, b = 1e30f;
            for (int k = 0; k < 9; ++k) {
                const float h = f.elevation(Vector3Normalize(dir + e1 * ((k % 3 - 1) / R) + e2 * ((k / 3 - 1) / R)), 0.0f);
                a = std::max(a, h); b = std::min(b, h);
            }
            const size_t q = (size_t)j * N + i;
            dirs[q] = dir;
            pt[q] = Top(pointSolid, dir, R, a + 14.0f, b - 30.0f);
            dt[q] = Top(drawnSolid, dir, R, a + 14.0f, b - 30.0f);
        }
        if (d.blocks.size() > 3000) d.blocks.clear();
        if (j % 8 == 0) { printf("meshgap: hole: row %d of %d\n", j, N); fflush(stdout); }
    }
    int cols = 0, over1 = 0, over4 = 0, under1 = 0, real1 = 0, real4 = 0, noP = 0, shown = 0;
    float worst = 0, worstReal = 0;
    for (int j = 2; j < N - 2; ++j)
        for (int i = 2; i < N - 2; ++i) {
            const size_t q = (size_t)j * N + i;
            if (std::isnan(dt[q])) continue;
            ++cols;
            if (std::isnan(pt[q])) { ++noP; continue; }
            const float drop = dt[q] - pt[q];
            worst = std::max(worst, drop);
            over1 += drop > 1.0f; over4 += drop > 4.0f; under1 += drop < -1.0f;
            if (drop <= 1.0f) continue;
            float near = -1e30f; // the highest collision ground within 2 m: a wall merely shifted sideways has it there
            for (int b = -2; b <= 2; ++b)
                for (int a = -2; a <= 2; ++a)
                    if (a * a + b * b <= 5 && !std::isnan(pt[q + b * N + a])) near = std::max(near, pt[q + b * N + a]);
            const float gap = dt[q] - near;
            worstReal = std::max(worstReal, gap);
            real1 += gap > 1.0f; real4 += gap > 4.0f;
            if (gap > 4.0f && shown++ < 4) {
                printf("meshgap: fall-through candidate at lat %.6f lon %.6f: drawn ground %.1f, collision ground %.1f, best within 2 m %.1f\n",
                       asinf(dirs[q].y) * RAD2DEG, atan2f(dirs[q].z, dirs[q].x) * RAD2DEG, dt[q], pt[q], near);
                Column("collision", pointSolid, dirs[q], R, dt[q] + 3.0f, pt[q] - 3.0f);
                Column("drawn", drawnSolid, dirs[q], R, dt[q] + 3.0f, pt[q] - 3.0f);
            }
        }
    printf("meshgap: fall-through: %d columns; drawn ground above collision ground by >1 m %d, >4 m %d (worst %.1f); of those not explained by a sideways shift within 2 m: >1 m %d, >4 m %d (worst %.1f); collision above drawn by >1 m %d; no collision ground at all %d\n",
           cols, over1, over4, worst, real1, real4, worstReal, under1, noP);
    fflush(stdout);
    d.blocks.clear();
}

// The drawn wall points with no collision surface near (as the measurement picked them), from the same 24 fullest chunks.
void Far(const PlanetField& f, Vector3 mid) {
    const float R = f.radius;
    const float size = kVoxelSize * (float)CHUNK_SIZE;
    const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(mid, Vector3{ 0, 1, 0 }));
    const Vector3 e2 = Vector3CrossProduct(mid, e1);
    std::set<std::tuple<int, int, int>> keys;
    for (float x = -kRadiusM; x <= kRadiusM; x += 2.0f)
        for (float y = -kRadiusM; y <= kRadiusM; y += 2.0f) {
            if (x * x + y * y > kRadiusM * kRadiusM) continue;
            const Vector3 d = Vector3Normalize(mid + e1 * (x / R) + e2 * (y / R));
            float a = 1e30f, b = -1e30f;
            for (Vector3 o : { Vector3{ 0, 0, 0 }, e1, Vector3Negate(e1), e2, Vector3Negate(e2) }) {
                const float h = f.elevation(Vector3Normalize(d + o * (2.0f / R)), 0.0f);
                a = std::min(a, h); b = std::max(b, h);
            }
            for (float h = a - 6.0f; h <= b + 6.0f; h += 2.0f) {
                const Vector3 p = d * (R + h);
                keys.insert({ (int)floorf(p.x / size), (int)floorf(p.y / size), (int)floorf(p.z / size) });
            }
        }
    auto collect = [&](const ChunkMeshData& m, std::vector<Sample>& wall) {
        const Vector3 org = m.key.origin();
        for (size_t t = 0; t + 2 < m.indices.size(); t += 3) {
            Vector3 v[3];
            for (int k = 0; k < 3; ++k) { const int i = m.indices[t + k]; v[k] = { m.positions[i * 3], m.positions[i * 3 + 1], m.positions[i * 3 + 2] }; }
            const Vector3 c = (v[0] + v[1] + v[2]) * (1.0f / 3.0f);
            if (c.x < 0 || c.y < 0 || c.z < 0 || c.x >= size || c.y >= size || c.z >= size) continue;
            const Vector3 p = org + c, up = Vector3Normalize(p);
            if (Vector3Distance(up, mid) * R > kRadiusM) continue;
            Vector3 n = Vector3Normalize(Vector3CrossProduct(v[1] - v[0], v[2] - v[0]));
            const int i0 = m.indices[t];
            if (Vector3DotProduct(n, { m.normals[i0 * 3], m.normals[i0 * 3 + 1], m.normals[i0 * 3 + 2] }) < 0) n = Vector3Negate(n);
            const float cs = Vector3DotProduct(n, up);
            if (cs < -0.2f || cs >= kWallCos) continue;
            wall.push_back({ p, n });
        }
    };
    static const TerrainDeltas none;
    std::vector<Sample> far;
    ChunkMeshData m;
    int meshed = 0;
    for (const auto& k : keys) {
        if (far.size() >= 12) break;
        const NodeKey key{ 0, std::get<0>(k), std::get<1>(k), std::get<2>(k) };
        const Vector3 cc = Vector3AddValue(key.origin(), 0.5f * size), cu = Vector3Normalize(cc);
        const float under = f.elevation(cu, 0.0f) - (Vector3Length(cc) - R);
        if (under < 6.0f || under > 28.0f || Vector3Distance(cu, mid) * R > kRadiusM) continue;
        m = ChunkMeshData{}; m.key = key; BuildChunkMesh(f, none, m);
        ++meshed;
        std::vector<Sample> wall;
        collect(m, wall);
        int here = 0;
        for (size_t i = 0; i < wall.size() && here < 2; i += std::max<size_t>(1, wall.size() / 6)) {
            const Sample& s = wall[i];
            const Vector3 up = Vector3Normalize(s.p);
            if (f.elevation(up, 0.0f) - (Vector3Length(s.p) - R) < 8.0f) continue;
            const Vector3 flat = Vector3Normalize(s.n - up * Vector3DotProduct(s.n, up));
            const Vector3 side = Vector3CrossProduct(up, flat);
            const Vector3 any[7] = { s.n, flat, side, up, Vector3Normalize(flat + up), Vector3Normalize(flat - up), Vector3Normalize(flat + side) };
            if (fabsf(Gap(f, s.p, any, 7, 8.0f)) >= 8.0f) { far.push_back(s); ++here; }
        }
    }
    printf("meshgap: far: meshed %d chunks\n", meshed);
    printf("meshgap: far: %zu wall points without a collision surface within 8 m\n", far.size());
    Drawn d{ f, {} };
    auto pointSolid = [&](Vector3 p) { return f.density(p, nullptr) >= ISO_LEVEL; };
    auto drawnSolid = [&](Vector3 p) { return d.at(p) >= ISO_LEVEL; };
    int enclosed = 0, open = 0, tried = 0;
    for (size_t i = 0; i < far.size() && i < 12; ++i) {
        const Sample& s = far[i];
        const Vector3 up = Vector3Normalize(s.p);
        const float alt = Vector3Length(s.p) - R, e = f.elevation(up, 0.0f);
        // Flood the drawn air from just in front of the point: does it reach the sky (8 m over the point ground there)?
        const Vector3 a0 = s.p + s.n * 0.3f;
        std::deque<std::tuple<int, int, int>> todo{ { (int)lroundf(a0.x / kVoxelSize), (int)lroundf(a0.y / kVoxelSize), (int)lroundf(a0.z / kVoxelSize) } };
        std::set<std::tuple<int, int, int>> seen{ todo.front() };
        bool sky = false; float hiAlt = alt, loAlt = alt, reach = 0;
        const bool startAir = d.corner(std::get<0>(todo.front()), std::get<1>(todo.front()), std::get<2>(todo.front())) < ISO_LEVEL;
        while (startAir && !todo.empty() && !sky && seen.size() < 150000) {
            const auto [x, y, z] = todo.front(); todo.pop_front();
            const Vector3 p = { x * kVoxelSize, y * kVoxelSize, z * kVoxelSize };
            const float h = Vector3Length(p) - R;
            hiAlt = std::max(hiAlt, h); loAlt = std::min(loAlt, h); reach = std::max(reach, Vector3Distance(p, a0));
            if (h > alt + (e - alt) + 4.0f) { sky = true; break; }
            const int nb[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
            for (const auto& o : nb) {
                const std::tuple<int, int, int> q{ x + o[0], y + o[1], z + o[2] };
                if (!seen.count(q) && d.corner(x + o[0], y + o[1], z + o[2]) < ISO_LEVEL) { seen.insert(q); todo.push_back(q); }
            }
        }
        (sky ? open : enclosed)++;
        printf("meshgap: far point %zu lat %.6f lon %.6f alt %.2f (%.1f m under point ground) n.up %.2f body %.2f %.2f %.2f normal %.3f %.3f %.3f; drawn air there %s: %zu cells, altitude %.1f..%.1f, reach %.1f m\n",
               i, asinf(up.y) * RAD2DEG, atan2f(up.z, up.x) * RAD2DEG, alt, e - alt, Vector3DotProduct(up, s.n), s.p.x, s.p.y, s.p.z, s.n.x, s.n.y, s.n.z,
               sky ? "REACHES the sky" : "enclosed (or over the cap)", seen.size(), loAlt, hiAlt, reach);
        if (tried++ < 4) {
            printf("meshgap:   density - iso along the normal at -0.5 -0.25 +0.25 +0.5 +2 +8 m: collision");
            for (float t : { -0.5f, -0.25f, 0.25f, 0.5f, 2.0f, 8.0f }) printf(" %.2f", f.density(s.p + s.n * t, nullptr) - ISO_LEVEL);
            printf(" | drawn");
            for (float t : { -0.5f, -0.25f, 0.25f, 0.5f, 2.0f, 8.0f }) printf(" %.2f", d.at(s.p + s.n * t) - ISO_LEVEL);
            printf("\n");
            const Vector3 col = Vector3Normalize(s.p + s.n * 0.3f);
            Column("collision", pointSolid, col, R, e + 14.0f, alt - 8.0f);
            Column("drawn", drawnSolid, col, R, e + 14.0f, alt - 8.0f);
        }
        if (d.blocks.size() > 3000) d.blocks.clear();
        fflush(stdout);
    }
    printf("meshgap: far: of the checked points, drawn air reaches the sky for %d, enclosed for %d\n", open, enclosed);
}
// Both sides of two far points: the exact height, the chunk's own lattice height and columns, and both densities.
void Probe(const PlanetField& f) {
    const float R = f.radius;
    const Vector3 pts[2] = { { 59224.02f, 13160.00f, -1177.06f }, { 59226.33f, 13159.67f, -1191.81f } };
    const Vector3 ns[2] = { { 0.215f, -0.974f, -0.065f }, { 0.033f, -0.060f, 0.998f } };
    for (int k = 0; k < 2; ++k) {
        for (float t : { -4.0f, -1.0f, -0.3f, -0.05f, 0.05f, 0.3f, 1.0f, 4.0f }) {
            Vector3 q = pts[k] + ns[k] * t;
            const Vector3 dir = Vector3Normalize(q);
            q = dir * (R + f.elevation(dir, 0.0f) - 8.0f); // 8 m under the exact ground on this column
            const float size = kVoxelSize * (float)CHUNK_SIZE;
            const NodeKey key{ 0, (int)floorf(q.x / size), (int)floorf(q.y / size), (int)floorf(q.z / size) };
            const ChunkBlock b = ChunkBlockOf(key);
            PlanetField::BlockGrid g;
            float lat = NAN, dens = NAN;
            PlanetField::Column3D col;
            const bool ok = f.prepareBlock(b.origin, b.stride, b.E, b.footprint, g);
            if (ok) { f.gridSurface(g, q, lat, col); f.sampleBlock(q, b.stride, 1, b.footprint, g, &dens); }
            printf("meshgap: probe %d t %+.2f chunk %d %d %d: exact fp0 %.2f fp1 %.2f lattice %.2f (grid %d %dx%d) col mask %.2f f %.2f wet %.2f river %.2f | 8 m down: collision %.2f drawn %.2f\n",
                   k, t, key.x, key.y, key.z, f.elevation(dir, 0.0f), f.elevation(dir, 1.0f), lat, (int)ok, g.nu, g.nv, col.mask, col.f, col.wet, col.river,
                   f.density(q, nullptr) - ISO_LEVEL, dens - ISO_LEVEL);
        }
        fflush(stdout);
    }
}
}

SCENARIO("world/mesh-collision-gap") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3000.0;
    s.record = false;
    s.step("measure", 3000.0, [](ScenarioCtx& c) {
        const float lat = 12.51559f, lon = -1.12695f;
        const Vector3 mid = { cosf(lat * DEG2RAD) * cosf(lon * DEG2RAD), sinf(lat * DEG2RAD), cosf(lat * DEG2RAD) * sinf(lon * DEG2RAD) };
        const char* what = getenv("MESHGAP_SITES");
        if (what && strchr(what, 'p')) Probe(*c.field);
        if (!what || strchr(what, 'f')) Far(*c.field, mid);
        if (!what || strchr(what, 'h')) Hole(*c.field, mid);
        return true;
    });
}

// The picture: at far point 2, from above and from beside, looking down where the drawn ground is missing.
SCENARIO("world/mesh-collision-gap-shot") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 800.0;
    s.record = false;
    s.needsRender = true;
    static const Vector3 at{ 59224.02f, 13160.00f, -1177.06f }, n{ 0.215f, -0.974f, -0.065f };
    s.step("look", 700.0, [](ScenarioCtx& c) {
        const Vector3 up = Vector3Normalize(at), in = at + n * 6.0f;
        const float R = c.field->radius, e = c.field->elevation(up, 0.0f);
        const Vector3 ground = Vector3Normalize(in) * (R + e);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, n));
        c.camera(ground + up * 14.0f + side * 14.0f, ground - up * 6.0f, up);
        if (c.t < 20.0 || !WorldIdle()) return false;
        c.shot("gorge3-low", 100.0);
        printf("meshgap: shot taken\n");
        fflush(stdout);
        return true;
    });
}
