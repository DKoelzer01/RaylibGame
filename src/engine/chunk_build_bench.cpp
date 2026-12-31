// (#2516) Measurement only: what today's whole near-chunk build costs in the baked preview (export) world, where every
// sample goes through BakedPreview::solid. Skipped unless RAYLIBGAME_CHUNK_BENCH names an export file (stacksim
// --export). Build -O3 before believing a number. One "cb," line per near chunk (median ms of the runs) for the table;
// the hash line per place covers every block sample and every mesh byte, to compare builds and the switch off.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "bakedpreview.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {
struct Fine { bakedfile::Grid g{}; std::vector<int32_t> h, water; std::vector<int8_t> massive; };

// Grid `want` of the file (coarsest first), for picking places.
bool ReadGrid(const std::string& path, int want, Fine& out) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    bakedfile::Header head;
    bool ok = fread(&head, sizeof head, 1, f) == 1 && fseek(f, (long)head.seqSteps * head.seqTall, SEEK_CUR) == 0;
    ok = ok && want < head.grids;
    for (int k = 0; ok && k <= want; ++k) {
        ok = fread(&out.g, sizeof out.g, 1, f) == 1;
        const size_t n = ok ? (size_t)out.g.w * out.g.h : 0;
        if (k < want) { ok = ok && fseek(f, (long)(n * 14), SEEK_CUR) == 0; continue; }
        out.h.resize(n); out.water.resize(n); out.massive.resize(n);
        ok = ok && fread(out.h.data(), 4, n, f) == n && fread(out.water.data(), 4, n, f) == n
             && fseek(f, (long)(n * 5), SEEK_CUR) == 0 && fread(out.massive.data(), 1, n, f) == n; // (bed, seq skipped)
    }
    fclose(f);
    return ok;
}

struct Place { const char* name; bool massive; double x, y, slope; int broken = 0; };

// Dry faces inside a grid, past its outer fade and outside `skip` (the finer grid), steepest first.
std::vector<Place> Faces(const Fine& fine, bool massive, const Fine* skip) {
    std::vector<Place> out;
    const int w = fine.g.w, margin = 40;
    for (int j = margin; j < fine.g.h - margin; j += 2)
        for (int i = margin; i < w - margin; i += 2) {
            const size_t k = (size_t)j * w + i;
            if ((fine.massive[k] >= 0) != massive || fine.water[k] != bakedfile::kNoLevel) continue;
            const double x = fine.g.x0 + (double)i * fine.g.cell, y = fine.g.y0 + (double)j * fine.g.cell;
            if (skip && x > skip->g.x0 - 50 && y > skip->g.y0 - 50 && x < skip->g.x0 + (double)(skip->g.w - 1) * skip->g.cell + 50
                && y < skip->g.y0 + (double)(skip->g.h - 1) * skip->g.cell + 50) continue;
            const double gx = (fine.h[k + 2] - fine.h[k - 2]) * 0.001 / (4.0 * fine.g.cell);
            const double gy = (fine.h[k + 2 * w] - fine.h[k - 2 * w]) * 0.001 / (4.0 * fine.g.cell);
            const double slope = std::hypot(gx, gy);
            if (slope < 0.8 || slope > 2.0) continue; // a rock face, not a single broken node
            out.push_back({ "", massive, x, y, slope });
        }
    std::stable_sort(out.begin(), out.end(), [](const Place& a, const Place& b) { return a.slope > b.slope; });
    return out;
}

double Median(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    return v.size() % 2 ? v[v.size() / 2] : 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
}
double Load() {
    double l = -1;
    if (FILE* f = fopen("/proc/loadavg", "r")) { if (fscanf(f, "%lf", &l) != 1) l = -1; fclose(f); }
    return l;
}
void Fnv(uint64_t& h, const void* p, size_t n) {
    for (size_t i = 0; i < n; ++i) { h ^= ((const uint8_t*)p)[i]; h *= 1099511628211ull; }
}
template <class T> void Fnv(uint64_t& h, const std::vector<T>& v) { if (!v.empty()) Fnv(h, v.data(), v.size() * sizeof(T)); }
double Ms(std::chrono::steady_clock::time_point from) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - from).count();
}
}

TEST(ChunkBuildBench, NearChunkInTheExportWorld) {
    const char* path = getenv("RAYLIBGAME_CHUNK_BENCH");
    if (!path) GTEST_SKIP() << "set RAYLIBGAME_CHUNK_BENCH=<export file>";
    const int runs = getenv("RAYLIBGAME_CHUNK_BENCH_RUNS") ? atoi(getenv("RAYLIBGAME_CHUNK_BENCH_RUNS")) : 15;
    std::string error;
    auto baked = BakedPreview::Load(path, error);
    ASSERT_TRUE(baked) << error;
    Fine mid, fine; // the 5 m grid and the 2 m box (the walkable land)
    ASSERT_TRUE(ReadGrid(path, 1, mid) && ReadGrid(path, 2, fine));
    const unsigned seed = 2571218620u; // terra's seed for --seed 42
    PlanetField field(seed, 60000.0f, false);
    field.setPreview(baked);
    field.foliage = true;
    field.foliageSeed = seed ^ 0x7aee5u;

    // The export holds no `broken` value, so the three massive places are three different faces; with the rock detail on
    // their `broken` is set by hand (quiet 0, mixed 500, broken 1000, the three cases of the evaluator). The game passes 0
    // everywhere, so mixed and broken run twice: "forced" and "game (0)".
    // The 2 m box of the seed 42 export has no massive rock, so they lie on the 5 m grid; "bedded5" shows what that changes.
    std::vector<Place> places;
    auto pick = [&](const char* name, bool massive, const Fine& grid, const Fine* skip) {
        for (Place p : Faces(grid, massive, skip)) {
            bool apart = true;
            for (const Place& o : places) apart = apart && std::hypot(o.x - p.x, o.y - p.y) > 150.0;
            if (!apart) continue;
            p.name = name; places.push_back(p); return;
        }
        ADD_FAILURE() << "no face for " << name;
    };
    pick("quiet", true, mid, &fine); pick("mixed", true, mid, &fine); pick("broken", true, mid, &fine);
    pick("bedded", false, fine, nullptr); pick("bedded5", false, mid, &fine);
    ASSERT_EQ(places.size(), 5u);
    Place mixed = places[1], broken = places[2];
    places[1].name = "mixed forced"; places[1].broken = 500; mixed.name = "mixed game (0)";
    places[2].name = "broken forced"; places[2].broken = 1000; broken.name = "broken game (0)";
    places.insert(places.begin() + 3, broken);
    places.insert(places.begin() + 2, mixed);

    bool detail = false;
#ifdef RAYLIBGAME_ROCK_DETAIL_HOOK
    detail = gBakedPreviewRockDetail;
#endif
    const TerrainDeltas deltas;
    printf("chunkbench: file %s, seed 42, %d runs, rock detail %s, load at start %.1f\n", path, runs, detail ? "ON" : "off", Load());
    for (const Place& p : places) {
#ifdef RAYLIBGAME_ROCK_DETAIL_HOOK
        gBakedPreviewRockBroken = p.broken;
#endif
        const Vector3 dir = baked->toDir(p.x, p.y, field.radius);
        const float ground = field.radius + baked->ground(dir, field.radius);
        const Vector3 at = Vector3Scale(dir, ground), eye = Vector3Scale(dir, ground + 1.7f);
        // Every level-0 chunk round the player: the game splits a node while the camera is closer than 2.5 x its size.
        const float half = NodeKey{ 1, 0, 0, 0 }.size(), reach = 2.5f * half;
        const int r = (int)(reach / half) + 1;
        std::vector<NodeKey> keys;
        for (int z = -r; z <= r; ++z)
            for (int y = -r; y <= r; ++y)
                for (int x = -r; x <= r; ++x) {
                    const NodeKey up = { 1, (int)std::floor(eye.x / half) + x, (int)std::floor(eye.y / half) + y, (int)std::floor(eye.z / half) + z };
                    const Vector3 lo = up.origin(), hi = Vector3AddValue(lo, half);
                    const Vector3 near = { std::clamp(eye.x, lo.x, hi.x), std::clamp(eye.y, lo.y, hi.y), std::clamp(eye.z, lo.z, hi.z) };
                    if (Vector3Distance(eye, near) >= reach) continue;
                    for (int c = 0; c < 8; ++c) keys.push_back({ 0, up.x * 2 + (c & 1), up.y * 2 + ((c >> 1) & 1), up.z * 2 + (c >> 2) });
                }
        const float size = NodeKey{ 0, 0, 0, 0 }.size();
        const int cx = (int)std::floor(at.x / size), cy = (int)std::floor(at.y / size), cz = (int)std::floor(at.z / size);
        std::vector<std::vector<double>> ms(keys.size());
        std::vector<char> mesh(keys.size()), rock(keys.size());
        uint64_t hash = 14695981039346656037ull;
        size_t probes = 0, differ = 0, vertices = 0, probeVertices = 0;
        for (int run = -1; run < runs; ++run) // run -1 warms up, hashes and counts
            for (size_t k = 0; k < keys.size(); ++k) {
                ChunkMeshData out;
                out.key = keys[k];
                const auto t0 = std::chrono::steady_clock::now();
                BuildChunkMesh(field, deltas, out);
                if (run >= 0) { ms[k].push_back(Ms(t0)); continue; }
                const ChunkBlock b = ChunkBlockOf(keys[k]);
                std::vector<float> base((size_t)b.E * b.E * b.E);
                field.baseDensityBlock(b.origin, b.stride, b.E, b.footprint, base.data());
                Fnv(hash, base); Fnv(hash, out.positions); Fnv(hash, out.normals); Fnv(hash, out.colors); Fnv(hash, out.texcoords);
                Fnv(hash, out.texcoords2); Fnv(hash, out.tangents); Fnv(hash, out.occlusion); Fnv(hash, out.matIds);
                mesh[k] = !out.positions.empty();
#ifdef RAYLIBGAME_ROCK_DETAIL_HOOK
                if (detail) rock[k] = baked->solidBlock(b.origin, b.stride, b.E, b.footprint, field.radius, field.maxRadius() - field.radius, base.data()) > 0;
#endif
                if (!rock[k]) continue;
                // The sky probe's up ray past the block reads single points (plain ground); the mesh has the detail.
                const Vector3 lo = Vector3AddValue(b.origin, 0.0f), hi = Vector3AddValue(b.origin, (b.E - 1) * b.stride);
                for (size_t v = 0; v + 2 < out.positions.size(); v += 3) {
                    Vector3 q = Vector3Add(keys[k].origin(), { out.positions[v], out.positions[v + 1], out.positions[v + 2] });
                    q = Vector3Add(q, Vector3Scale({ out.normals[v], out.normals[v + 1], out.normals[v + 2] }, 0.5f * b.stride));
                    const Vector3 u = Vector3Normalize(q);
                    bool any = false;
                    for (float dist : { 1.0f, 1.5f, 2.0f, 3.0f, 4.0f, 6.0f, 8.0f, 12.0f }) {
                        const Vector3 s = Vector3Add(q, Vector3Scale(u, dist));
                        if (s.x >= lo.x && s.y >= lo.y && s.z >= lo.z && s.x <= hi.x && s.y <= hi.y && s.z <= hi.z) continue;
                        float d = 0.0f;
                        field.baseDensityBlock(s, b.stride, 1, b.footprint, &d);
                        ++probes;
                        if ((d >= ISO_LEVEL) != (field.density(s, &deltas, b.footprint) >= ISO_LEVEL)) { ++differ; any = true; }
                    }
                    ++vertices; probeVertices += any;
                }
            }
        size_t meshed = 0, marked = 0;
        for (size_t k = 0; k < keys.size(); ++k) {
            const NodeKey& key = keys[k];
            const bool surface = std::abs(key.x - cx) <= 1 && std::abs(key.y - cy) <= 1 && std::abs(key.z - cz) <= 1 && mesh[k];
            meshed += mesh[k]; marked += rock[k];
            printf("cb,%s,%d,%d,%d,%d,%d,%d,%.4f\n", p.name, key.x, key.y, key.z, (int)mesh[k], (int)rock[k], (int)surface, Median(ms[k]));
        }
        printf("chunkbench: %-15s at %.0f %.0f slope %.2f massive %d | near chunks %zu, with mesh %zu, with rock detail %zu | hash %016llx | load %.1f\n",
               p.name, p.x, p.y, p.slope, (int)p.massive, keys.size(), meshed, marked, (unsigned long long)hash, Load());
        if (detail)
            printf("chunkbench: %-15s sky probe past the block: %zu of %zu points read differently on plain ground, at %zu of %zu vertices\n",
                   p.name, differ, probes, probeVertices, vertices);
    }
    EXPECT_EQ(baked->generatorCallCount(), 0u);
}
#endif // RAYLIBGAME_UNIT_TESTS
