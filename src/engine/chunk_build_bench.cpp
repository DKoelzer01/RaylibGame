// (#2516) Measurement only: what today's whole near-chunk build costs in the baked preview (export) world, where every
// sample goes through BakedPreview::solid. Skipped unless RAYLIBGAME_CHUNK_BENCH names an export file (stacksim
// --export). Build -O3 before believing a number.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "bakedpreview.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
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

struct Place { const char* name; bool massive; double x, y, slope; };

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
double Ms(std::chrono::steady_clock::time_point from) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - from).count();
}
}

TEST(ChunkBuildBench, NearChunkInTheExportWorld) {
    const char* path = getenv("RAYLIBGAME_CHUNK_BENCH");
    if (!path) GTEST_SKIP() << "set RAYLIBGAME_CHUNK_BENCH=<export file>";
    const int runs = getenv("RAYLIBGAME_CHUNK_BENCH_RUNS") ? atoi(getenv("RAYLIBGAME_CHUNK_BENCH_RUNS")) : 11;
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

    // The export holds no `broken` value, so the three massive places are three different faces, not measured grades.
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

    // 16217's added time per 36^3 (block evaluator, band fill), by place name.
    const double added[] = { 3.64, 6.82, 3.95, 1.72, 1.72 };
    const TerrainDeltas deltas;
    printf("chunkbench: file %s, seed 42, %d runs, load at start %.1f\n", path, runs, Load());
    for (size_t n = 0; n < places.size(); ++n) {
        const Place& p = places[n];
        const Vector3 dir = baked->toDir(p.x, p.y, field.radius);
        const Vector3 at = Vector3Scale(dir, field.radius + baked->ground(dir, field.radius));
        const float size = NodeKey{ 0, 0, 0, 0 }.size();
        // The level-0 chunks round the face's point that have a mesh: the near chunks that hold its surface.
        std::vector<NodeKey> keys;
        for (int z = -1; z <= 1; ++z)
            for (int y = -1; y <= 1; ++y)
                for (int x = -1; x <= 1; ++x) {
                    ChunkMeshData out;
                    out.key = { 0, (int)std::floor(at.x / size) + x, (int)std::floor(at.y / size) + y, (int)std::floor(at.z / size) + z };
                    BuildChunkMesh(field, deltas, out);
                    if (!out.positions.empty()) keys.push_back(out.key);
                }
        ASSERT_FALSE(keys.empty()) << p.name;
        std::vector<double> build, sample;
        size_t vertices = 0;
        for (int r = -1; r < runs; ++r) { // run -1 warms up
            std::vector<double> ms, only;
            vertices = 0;
            for (const NodeKey& key : keys) {
                ChunkMeshData out;
                out.key = key;
                auto t0 = std::chrono::steady_clock::now();
                BuildChunkMesh(field, deltas, out);
                ms.push_back(Ms(t0));
                vertices += out.positions.size();
                const ChunkBlock b = ChunkBlockOf(key);
                std::vector<float> base((size_t)b.E * b.E * b.E);
                t0 = std::chrono::steady_clock::now();
                field.baseDensityBlock(b.origin, b.stride, b.E, b.footprint, base.data());
                only.push_back(Ms(t0));
            }
            if (r < 0) continue;
            build.push_back(Median(ms));
            sample.push_back(Median(only));
        }
        const double med = Median(build);
        printf("chunkbench: %-6s at %.0f %.0f slope %.2f massive %d | chunks %zu, vertices %zu | build median %.2f ms (runs %.2f..%.2f), "
               "of it samples %.2f ms | forecast added %.2f ms = %.1f%% | load %.1f\n",
               p.name, p.x, p.y, p.slope, (int)p.massive, keys.size(), vertices, med, *std::min_element(build.begin(), build.end()),
               *std::max_element(build.begin(), build.end()), Median(sample), added[n], 100.0 * added[n] / med, Load());
    }
    EXPECT_EQ(baked->generatorCallCount(), 0u);
}
#endif // RAYLIBGAME_UNIT_TESTS
