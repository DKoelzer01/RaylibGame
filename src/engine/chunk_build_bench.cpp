// (#2516) Measurement only: what the rock detail adds to a whole near-chunk build in the baked preview (export) world.
// Skipped unless RAYLIBGAME_CHUNK_BENCH names an export file (stacksim --export). Build -O3 before believing a number.
// Every chunk is built off, on, on, off right after each other in this one process and thread (the order swapped chunk to
// chunk and pass to pass), after one untimed build of each side. Time is this thread's CPU time; wall time beside it.
// "Off" is this build with the switch off. _CONTROL=1: both sides off (the way's own error). _PLACE=<row 0..6> and
// _PART=<i>/<n> split the work into calls; _RUNS = passes (15). One "cb," line per near chunk (the on/off CPU ratio of
// each pass, then summed CPU and wall ms) for the table.
// _EDIT=1: instead of the plain near chunks, each place's builds over edits (rows "<place>+<kind>"): "stroke" every near
// chunk with a mesh, holding one 1.2 m dig of its own; "room" the near chunks holding a dug-out room; "coarse-stroke" and
// "coarse-room" the 2, 4 and 8 m stride nodes over one such dig and over that room. Each side's edits are dug with its own
// switch.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "bakedpreview.h"
#include "voxel.h"
#include "terraindeltas.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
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
double CpuMs() { // this thread's CPU time
    timespec t{};
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return (double)t.tv_sec * 1e3 + (double)t.tv_nsec * 1e-6;
}
double WallMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

using Deltas = std::shared_ptr<const TerrainDeltas>;
struct Item { NodeKey key; const TerrainDeltas* d[2]; std::string name; };

Deltas Dug(const PlanetField& field, const std::vector<Vector3>& at) {
    TerrainDeltas empty;
    TerrainDeltasBuilder b(empty);
    for (Vector3 c : at) {
        TerrainEdit e{};
        e.center = c; e.radius = 1.2f; e.carve = true;
        b.apply(e, field);
    }
    return b.finish();
}
// Does a sample of the chunk's own block carry an edit?
bool Holds(const TerrainDeltas& d, const NodeKey& key) {
    const ChunkBlock b = ChunkBlockOf(key);
    for (int z = 0; z < b.E; ++z)
        for (int y = 0; y < b.E; ++y)
            for (int x = 0; x < b.E; ++x)
                if (d.sample({ b.origin.x + x * b.stride, b.origin.y + y * b.stride, b.origin.z + z * b.stride }) != 0.0f) return true;
    return false;
}

// The builds over edits round the surface point `at` (see _EDIT above). `owned` keeps the edits alive.
std::vector<Item> EditItems(const PlanetField& field, const std::vector<NodeKey>& near, Vector3 at, const std::string& place,
                            bool control, std::vector<Deltas>& owned) {
    std::vector<Item> out;
    const TerrainDeltas none;
    auto both = [&](const std::vector<Vector3>& strokes, const TerrainDeltas* (&d)[2]) {
        for (int side = 0; side < 2; ++side) {
            gBakedPreviewRockDetail = side == 1 && !control;
            owned.push_back(Dug(field, strokes));
            d[side] = owned.back().get();
        }
        gBakedPreviewRockDetail = false;
    };
    for (const NodeKey& key : near) {
        ChunkMeshData m;
        m.key = key;
        BuildChunkMesh(field, none, m);
        if (m.positions.empty()) continue;
        const Vector3 o = key.origin(), mid = Vector3AddValue(o, 0.5f * key.size());
        Vector3 hit{};
        float best = 1e30f;
        for (size_t v = 0; v + 2 < m.positions.size(); v += 3) {
            const Vector3 p = { o.x + m.positions[v], o.y + m.positions[v + 1], o.z + m.positions[v + 2] };
            const float far = Vector3Distance(p, mid);
            if (far < best) { best = far; hit = p; }
        }
        Item item{ key, { nullptr, nullptr }, place + "+stroke" };
        both({ hit }, item.d);
        out.push_back(item);
    }
    // The room: 5 x 5 x 3 strokes 1.2 m apart (about 7 x 7 x 5 m), its middle 2 m under the surface point.
    const Vector3 up = Vector3Normalize(at), east = Vector3Normalize(Vector3Perpendicular(up)), north = Vector3CrossProduct(up, east);
    const Vector3 middle = Vector3Subtract(at, Vector3Scale(up, 2.0f));
    std::vector<Vector3> room;
    for (int i = -2; i <= 2; ++i)
        for (int j = -2; j <= 2; ++j)
            for (int k = -1; k <= 1; ++k)
                room.push_back(Vector3Add(middle, Vector3Add(Vector3Scale(east, 1.2f * i), Vector3Add(Vector3Scale(north, 1.2f * j), Vector3Scale(up, 1.2f * k)))));
    const TerrainDeltas* dug[2];
    both(room, dug);
    for (const NodeKey& key : near)
        if (Holds(*dug[0], key)) out.push_back({ key, { dug[0], dug[1] }, place + "+room" });
    const TerrainDeltas* one[2];
    both({ at }, one);
    // Coarse nodes (stride 2, 4, 8 m) whose box the edit's box touches.
    auto coarse = [&](const TerrainDeltas* const (&d)[2], Vector3 c, float reach, const char* kind) {
        for (int level = 3; level <= 5; ++level) {
            const float size = NodeKey{ level, 0, 0, 0 }.size();
            auto of = [&](float v) { return (int)std::floor(v / size); };
            for (int z = of(c.z - reach); z <= of(c.z + reach); ++z)
                for (int y = of(c.y - reach); y <= of(c.y + reach); ++y)
                    for (int x = of(c.x - reach); x <= of(c.x + reach); ++x)
                        out.push_back({ { level, x, y, z }, { d[0], d[1] }, place + "+" + kind });
        }
    };
    coarse(one, at, 1.2f, "coarse-stroke");
    coarse(dug, middle, 3.6f, "coarse-room");
    return out;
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

    const bool control = getenv("RAYLIBGAME_CHUNK_BENCH_CONTROL") != nullptr;
    const int only = getenv("RAYLIBGAME_CHUNK_BENCH_PLACE") ? atoi(getenv("RAYLIBGAME_CHUNK_BENCH_PLACE")) : -1;
    int part = 0, parts = 1;
    if (const char* e = getenv("RAYLIBGAME_CHUNK_BENCH_PART")) ASSERT_EQ(sscanf(e, "%d/%d", &part, &parts), 2);
    ASSERT_TRUE(parts > 0 && part >= 0 && part < parts);
    const TerrainDeltas deltas;
    const bool editing = getenv("RAYLIBGAME_CHUNK_BENCH_EDIT") != nullptr;
    printf("chunkbench: file %s, seed 42, %d passes, %s, part %d/%d, load at start %.1f\n", path, runs,
           control ? "CONTROL off/off" : "off/on", part, parts, Load());
    for (size_t row = 0; row < places.size(); ++row) {
        if (only >= 0 && (size_t)only != row) continue;
        const Place& p = places[row];
        gBakedPreviewRockBroken = p.broken;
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
        std::vector<Deltas> owned;
        std::vector<Item> items;
        if (editing) items = EditItems(field, keys, at, p.name, control, owned);
        else for (const NodeKey& key : keys) items.push_back({ key, { &deltas, &deltas }, p.name });
        struct Chunk { std::vector<double> ratio; double cpu[2] = {}, wall[2] = {}; bool mesh = false, rock = false; };
        std::vector<Chunk> chunks(items.size());
        uint64_t hash[2] = { 14695981039346656037ull, 14695981039346656037ull };
        // The block path with no rule (solidBlock at footprint 2) against the point path (switch off), on every chunk;
        // and the whole mesh off / on on the chunks without marked rock (there "on" is that block path).
        size_t plain = 0, plainMeshDiffer = 0, samples = 0, samplesDiffer = 0;
        auto build = [&](size_t k, int side, ChunkMeshData& out) {
            gBakedPreviewRockDetail = side == 1 && !control;
            out.key = items[k].key;
            BuildChunkMesh(field, *items[k].d[side], out);
        };
        for (size_t k = (size_t)part; k < items.size(); k += (size_t)parts) { // counts and hashes, both sides
            const ChunkBlock b = ChunkBlockOf(items[k].key);
            std::vector<float> base((size_t)b.E * b.E * b.E), off, block(base.size());
            uint64_t mesh[2] = { 14695981039346656037ull, 14695981039346656037ull };
            for (int side = 0; side < 2; ++side) {
                ChunkMeshData out;
                build(k, side, out);
                field.baseDensityBlock(b.origin, b.stride, b.E, b.footprint, base.data());
                if (side == 0) { // the single samples (baseDensityBlock itself takes the block path for the preview)
                    off.resize(base.size());
                    field.DensityField::baseDensityBlock(b.origin, b.stride, b.E, b.footprint, off.data());
                }
                for (uint64_t* h : { &hash[side], &mesh[side] }) {
                    Fnv(*h, base); Fnv(*h, out.positions); Fnv(*h, out.normals); Fnv(*h, out.colors);
                    Fnv(*h, out.texcoords); Fnv(*h, out.texcoords2); Fnv(*h, out.tangents);
                    Fnv(*h, out.occlusion); Fnv(*h, out.matIds);
                }
                if (side == 0) chunks[k].mesh = !out.positions.empty();
            }
            const float top = field.maxRadius() - field.radius;
            baked->solidBlock(b.origin, b.stride, b.E, 2.0f, field.radius, top, block.data());
            for (size_t i = 0; i < block.size(); ++i) {
                const float v = ISO_LEVEL + DENSITY_GRADIENT * block[i];
                ++samples; samplesDiffer += memcmp(&v, &off[i], sizeof v) != 0;
            }
            chunks[k].rock = baked->solidBlock(b.origin, b.stride, b.E, b.footprint, field.radius, top, base.data()) > 0;
            if (!chunks[k].rock) { ++plain; plainMeshDiffer += mesh[0] != mesh[1]; }
        }
        printf("chunkbench: %-15s block path without rule: %zu of %zu samples differ from the point path | chunks without rock %zu, whose mesh differs off/on %zu\n",
               p.name, samplesDiffer, samples, plain, plainMeshDiffer);
        for (int pass = 0; pass < runs; ++pass)
            for (size_t k = (size_t)part; k < items.size(); k += (size_t)parts) {
                const int first = (int)((k + (size_t)pass) & 1); // the side built first, and last
                for (int side : { first, 1 - first }) { ChunkMeshData out; build(k, side, out); } // warm-up, untimed
                double cpu[2] = {};
                for (int side : { first, 1 - first, 1 - first, first }) {
                    ChunkMeshData out;
                    const double w0 = WallMs(), c0 = CpuMs();
                    build(k, side, out);
                    cpu[side] += CpuMs() - c0;
                    chunks[k].wall[side] += WallMs() - w0;
                }
                chunks[k].cpu[0] += cpu[0]; chunks[k].cpu[1] += cpu[1];
                chunks[k].ratio.push_back(cpu[1] / cpu[0]);
            }
        gBakedPreviewRockDetail = false;
        size_t built = 0, meshed = 0, marked = 0;
        for (size_t k = (size_t)part; k < items.size(); k += (size_t)parts) {
            const NodeKey& key = items[k].key;
            const Chunk& c = chunks[k];
            const bool surface = key.level == 0 && std::abs(key.x - cx) <= 1 && std::abs(key.y - cy) <= 1 && std::abs(key.z - cz) <= 1 && c.mesh;
            ++built; meshed += c.mesh; marked += c.rock;
            printf("cb,%s,%d,%d,%d,%d,%d,%d,", items[k].name.c_str(), key.x, key.y, key.z, (int)c.mesh, (int)c.rock, (int)surface);
            for (size_t i = 0; i < c.ratio.size(); ++i) printf("%s%.4f", i ? " " : "", c.ratio[i]);
            printf(",%.3f,%.3f,%.3f,%.3f\n", c.cpu[0], c.cpu[1], c.wall[0], c.wall[1]);
        }
        printf("chunkbench: %-15s at %.0f %.0f slope %.2f massive %d | near chunks %zu of %zu, with mesh %zu, with rock detail %zu | hash off %016llx on %016llx | load %.1f\n",
               p.name, p.x, p.y, p.slope, (int)p.massive, built, items.size(), meshed, marked, (unsigned long long)hash[0],
               (unsigned long long)hash[1], Load());
    }
    EXPECT_EQ(baked->generatorCallCount(), 0u);
}
#endif // RAYLIBGAME_UNIT_TESTS
