// (#2516) Rock detail in the preview world, behind its switch: mesh and collision, edits, digging, probes. The world is a
// file written here: one 5 m grid, a ramp of slope 1.5; south of y = 0 massive granite, north of it layered (bed
// sequence 42, whose sandstone is 40 m thick: a node needs hard rock over three nodes of height to be marked).
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "bakedpreview.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cstring>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
constexpr float kRadius = 60000.0f;
constexpr int kNodes = 101, kCell = 5, kFrom = -250;

std::shared_ptr<const BakedPreview> RampWorld() {
    const std::string path = ::testing::TempDir() + "rockdetail_ramp.rgbp";
    bakedfile::Header head;
    head.seqSteps = 1; head.seqTall = 1; head.grids = 1;
    const bakedfile::Grid grid = { kFrom, kFrom, kCell, kNodes, kNodes };
    const size_t n = (size_t)kNodes * kNodes;
    std::vector<int32_t> h(n), water(n, bakedfile::kNoLevel), bed(n, 0);
    std::vector<uint8_t> seq(n, 42);
    std::vector<int8_t> massive(n, bakedfile::kLayered);
    for (int j = 0; j < kNodes; ++j)
        for (int i = 0; i < kNodes; ++i) {
            const size_t k = (size_t)j * kNodes + i;
            h[k] = 500000 + (kFrom + i * kCell) * 1500;
            if (kFrom + j * kCell < 0) massive[k] = 1; // the game's granite
        }
    const uint8_t beds = 0;
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return nullptr;
    fwrite(&head, sizeof head, 1, f); fwrite(&beds, 1, 1, f); fwrite(&grid, sizeof grid, 1, f);
    fwrite(h.data(), 4, n, f); fwrite(water.data(), 4, n, f); fwrite(bed.data(), 4, n, f);
    fwrite(seq.data(), 1, n, f); fwrite(massive.data(), 1, n, f);
    fclose(f);
    std::string error;
    return BakedPreview::Load(path, error);
}

// Two grids of the same ramp: 5 m, and a 2 m box (x, y in -60..60) inside it whose rock differs (another massive type,
// other beds), so that the detail's weight, type and bed all change at the box's border.
std::shared_ptr<const BakedPreview> TwoGridWorld() {
    const std::string path = ::testing::TempDir() + "rockdetail_two.rgbp";
    bakedfile::Header head;
    head.seqSteps = 1; head.seqTall = 1; head.grids = 2;
    const uint8_t beds = 0;
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return nullptr;
    fwrite(&head, sizeof head, 1, f); fwrite(&beds, 1, 1, f);
    for (const bakedfile::Grid& grid : { bakedfile::Grid{ kFrom, kFrom, kCell, kNodes, kNodes }, bakedfile::Grid{ -60, -60, 2, 61, 61 } }) {
        const bool box = grid.cell == 2;
        const size_t n = (size_t)grid.w * grid.h;
        std::vector<int32_t> h(n), water(n, bakedfile::kNoLevel), bed(n, box ? 7000 : 0);
        std::vector<uint8_t> seq(n, 42);
        std::vector<int8_t> massive(n, bakedfile::kLayered);
        for (int j = 0; j < grid.h; ++j)
            for (int i = 0; i < grid.w; ++i) {
                const size_t k = (size_t)j * grid.w + i;
                h[k] = 500000 + (grid.x0 + i * grid.cell) * 1500;
                if (grid.y0 + j * grid.cell < 0) massive[k] = box ? 2 : 1;
            }
        fwrite(&grid, sizeof grid, 1, f);
        fwrite(h.data(), 4, n, f); fwrite(water.data(), 4, n, f); fwrite(bed.data(), 4, n, f);
        fwrite(seq.data(), 1, n, f); fwrite(massive.data(), 1, n, f);
    }
    fclose(f);
    std::string error;
    return BakedPreview::Load(path, error);
}

// The detail's offset on the plain ground at (x, y).
float Offset(const BakedPreview& baked, double x, double y) {
    const Vector3 dir = baked.toDir(x, y, kRadius);
    const Vector3 p = Vector3Scale(dir, kRadius + baked.ground(dir, kRadius));
    return baked.solid(p, kRadius, 1.0f) - baked.solid(p, kRadius, 2.0f);
}

// Along a box's border: fn(inside, outside, farther out), points 2 cm in, 2 cm out and 6 cm out.
template <class Fn> void EachBorder(const bakedfile::Grid& g, Fn&& fn) {
    const double x0 = g.x0, y0 = g.y0, x1 = g.x0 + (double)(g.w - 1) * g.cell, y1 = g.y0 + (double)(g.h - 1) * g.cell;
    struct P { double x, y; };
    for (double x = x0 + 0.25; x < x1; x += 0.5) {
        fn(P{ x, y0 + 0.02 }, P{ x, y0 - 0.02 }, P{ x, y0 - 0.06 });
        fn(P{ x, y1 - 0.02 }, P{ x, y1 + 0.02 }, P{ x, y1 + 0.06 });
    }
    for (double y = y0 + 0.25; y < y1; y += 0.5) {
        fn(P{ x0 + 0.02, y }, P{ x0 - 0.02, y }, P{ x0 - 0.06, y });
        fn(P{ x1 - 0.02, y }, P{ x1 + 0.02, y }, P{ x1 + 0.06, y });
    }
}

struct Switch { // restores it
    const bool was = gBakedPreviewRockDetail;
    explicit Switch(bool on) { gBakedPreviewRockDetail = on; }
    ~Switch() { gBakedPreviewRockDetail = was; }
    void set(bool on) { gBakedPreviewRockDetail = on; }
};

struct World {
    std::shared_ptr<const BakedPreview> baked = RampWorld();
    PlanetField field{ 1u, kRadius, false };
    World() { field.setPreview(baked); }
    Vector3 surface(double x, double y) const { // on the plain ground
        const Vector3 dir = baked->toDir(x, y, kRadius);
        return Vector3Scale(dir, kRadius + baked->ground(dir, kRadius));
    }
    float plain(Vector3 p) const { return ISO_LEVEL + DENSITY_GRADIENT * baked->solid(p, kRadius); }
};

ChunkBlock BlockAt(Vector3 p) {
    const float size = NodeKey{ 0, 0, 0, 0 }.size();
    return ChunkBlockOf({ 0, (int)std::floor(p.x / size), (int)std::floor(p.y / size), (int)std::floor(p.z / size) });
}
std::vector<float> Block(const PlanetField& f, const ChunkBlock& b, float footprint) {
    std::vector<float> out((size_t)b.E * b.E * b.E);
    f.baseDensityBlock(b.origin, b.stride, b.E, footprint, out.data());
    return out;
}
template <class Fn> void EachSample(const ChunkBlock& b, Fn&& fn) { // (tilted against the file's x, y, z, as in the game)
    size_t i = 0;
    for (int z = 0; z < b.E; ++z)
        for (int y = 0; y < b.E; ++y)
            for (int x = 0; x < b.E; ++x, ++i) fn(i, Vector3{ b.origin.x + x * b.stride, b.origin.y + y * b.stride, b.origin.z + z * b.stride });
}
bool Same(float a, float b) { return std::memcmp(&a, &b, sizeof a) == 0; }

// A chunk on the face whose block the detail changes, massive (y < 0) or layered (y > 0).
bool MarkedChunk(World& w, double y, ChunkBlock& out) {
    Switch on(true);
    for (double x = -100; x < 100; x += 5) {
        const ChunkBlock b = BlockAt(w.surface(x, y));
        const std::vector<float> with = Block(w.field, b, b.footprint);
        int changed = 0;
        EachSample(b, [&](size_t i, Vector3 p) { changed += std::fabs(with[i] - w.plain(p)) > 0.02f; });
        if (changed > 100) { out = b; return true; }
    }
    return false;
}
}

TEST(Stack, RockDetailGameOffIsThePlainGround) {
    World w;
    ASSERT_TRUE(w.baked);
    Switch off(false);
    for (double y : { -60.0, 60.0 }) {
        const ChunkBlock b = BlockAt(w.surface(20, y));
        ASSERT_LE(b.footprint, 1.0f);
        const std::vector<float> block = Block(w.field, b, b.footprint);
        size_t differ = 0;
        EachSample(b, [&](size_t i, Vector3 p) { differ += !Same(block[i], w.plain(p)) || !Same(w.field.baseDensity(p), w.plain(p)); });
        EXPECT_EQ(differ, 0u) << "y " << y;
    }
}

TEST(Stack, RockDetailGameMeshAndCollisionAgree) {
    World w;
    ASSERT_TRUE(w.baked);
    for (double y : { -60.0, 60.0 }) {
        ChunkBlock b;
        ASSERT_TRUE(MarkedChunk(w, y, b)) << "y " << y;
        Switch on(true);
        for (float fp : { 1.0f, 1.5f }) { // full, and half
            const std::vector<float> block = Block(w.field, b, fp);
            size_t mesh = 0, collision = 0;
            EachSample(b, [&](size_t i, Vector3 p) {
                mesh += !Same(block[i], w.field.baseDensityLod(p, fp));
                if (fp == 1.0f) collision += !Same(block[i], w.field.baseDensity(p));
            });
            EXPECT_EQ(mesh, 0u) << "y " << y << " fp " << fp;
            EXPECT_EQ(collision, 0u) << "y " << y << " fp " << fp;
        }
        const std::vector<float> coarse = Block(w.field, b, 2.0f);
        size_t differ = 0;
        EachSample(b, [&](size_t i, Vector3 p) { differ += !Same(coarse[i], w.plain(p)) || !Same(w.field.baseDensityLod(p, 2.0f), w.plain(p)); });
        EXPECT_EQ(differ, 0u) << "from 2 m the plain ground, y " << y;
    }
}

// A finer grid's rock detail meets the coarser one's without a step: just inside its border it is the coarser grid's (the
// world of that grid alone). Mesh and collision agree there too.
TEST(Stack, RockDetailGameGridSeam) {
    const auto coarse = RampWorld();
    World w;
    w.baked = TwoGridWorld();
    ASSERT_TRUE(coarse && w.baked);
    w.field.setPreview(w.baked);
    float differ = 0.0f, most = 0.0f;
    EachBorder({ -60, -60, 2, 61, 61 }, [&](auto in, auto, auto) {
        const float want = Offset(*coarse, in.x, in.y);
        most = std::max(most, std::fabs(want));
        differ = std::max(differ, std::fabs(Offset(*w.baked, in.x, in.y) - want));
    });
    printf("rockdetail seam, test world: just inside the box, max difference from the coarse grid alone %.3f m of %.3f m\n", differ, most);
    EXPECT_GT(most, 0.1f);
    EXPECT_LT(differ, 0.005f);
    Switch on(true);
    for (double x : { -60.0, -40.0, 60.0 })
        for (double y : { -30.0, 30.0 }) {
            const ChunkBlock b = BlockAt(w.surface(x, y));
            for (float fp : { 1.0f, 1.5f }) {
                const std::vector<float> block = Block(w.field, b, fp);
                size_t differ = 0;
                EachSample(b, [&](size_t i, Vector3 p) { differ += !Same(block[i], w.field.baseDensityLod(p, fp)); });
                EXPECT_EQ(differ, 0u) << "x " << x << " y " << y << " fp " << fp;
            }
        }
}

// The same step at every finer grid's border of an export file (a measurement, env-gated).
TEST(Stack, RockDetailGameGridSeamExport) {
    const char* path = getenv("RAYLIBGAME_SEAM_FILE");
    if (!path) GTEST_SKIP() << "set RAYLIBGAME_SEAM_FILE=<export file>";
    std::string error;
    const auto baked = BakedPreview::Load(path, error);
    ASSERT_TRUE(baked) << error;
    FILE* f = fopen(path, "rb");
    ASSERT_TRUE(f);
    const bakedfile::Header& head = baked->header();
    fseek(f, (long)(sizeof head + (size_t)head.seqSteps * head.seqTall), SEEK_SET);
    for (int k = 0; k < head.grids; ++k) {
        bakedfile::Grid g{};
        ASSERT_EQ(fread(&g, sizeof g, 1, f), 1u);
        fseek(f, (long)g.w * g.h * 14, SEEK_CUR);
        if (k == 0) continue;
        float step = 0.0f, own = 0.0f; // own: the rule's change over the same 4 cm with both points outside
        EachBorder(g, [&](auto in, auto out, auto farther) {
            const float at = Offset(*baked, out.x, out.y);
            step = std::max(step, std::fabs(Offset(*baked, in.x, in.y) - at));
            own = std::max(own, std::fabs(Offset(*baked, farther.x, farther.y) - at));
        });
        printf("rockdetail seam, export %d m grid: max step %.3f m across the border, %.3f m beside it\n", g.cell, step, own);
        EXPECT_LT(step, 0.1f);
    }
    fclose(f);
}

namespace {
std::shared_ptr<const TerrainDeltas> Dig(const PlanetField& field, Vector3 at, float radius) {
    TerrainDeltas empty;
    TerrainDeltasBuilder b(empty);
    TerrainEdit e{};
    e.center = at; e.radius = radius; e.carve = true;
    b.apply(e, field);
    return b.finish();
}
}

TEST(Stack, RockDetailGameDigging) {
    World w;
    ASSERT_TRUE(w.baked);
    for (double y : { -60.0, 60.0 }) {
        ChunkBlock b;
        ASSERT_TRUE(MarkedChunk(w, y, b)) << "y " << y;
        Switch on(true);
        // A point of that block the detail made rock of: air on the plain ground.
        Vector3 rock{};
        float most = 0.0f;
        EachSample(b, [&](size_t, Vector3 p) {
            const float plain = w.plain(p), with = w.field.baseDensity(p);
            if (plain < ISO_LEVEL && with >= ISO_LEVEL && with - plain > most) { most = with - plain; rock = p; }
        });
        ASSERT_GT(most, 0.0f) << "y " << y;
        const auto dug = Dig(w.field, rock, 1.5f);
        EXPECT_LT(w.field.density(rock, dug.get()), ISO_LEVEL);
        ChunkMeshData before, after;
        before.key = after.key = { 0, (int)std::floor(rock.x / NodeKey{ 0, 0, 0, 0 }.size()), (int)std::floor(rock.y / NodeKey{ 0, 0, 0, 0 }.size()), (int)std::floor(rock.z / NodeKey{ 0, 0, 0, 0 }.size()) };
        BuildChunkMesh(w.field, TerrainDeltas(), before);
        BuildChunkMesh(w.field, *dug, after);
        EXPECT_NE(before.positions, after.positions);
    }
}

// An edit made with the switch off is kept when it goes on: well inside a dug sphere stays air. Its rim can move with
// the ground under it, by the detail's 0.5 m at most.
TEST(Stack, RockDetailGameOldEditsStay) {
    World w;
    ASSERT_TRUE(w.baked);
    Switch sw(false);
    for (double y : { -60.0, 60.0 }) {
        ChunkBlock b;
        ASSERT_TRUE(MarkedChunk(w, y, b)) << "y " << y;
        sw.set(false);
        Vector3 at{};
        float most = 0.0f;
        EachSample(b, [&](size_t, Vector3 p) {
            const float plain = w.plain(p);
            sw.set(true);
            const float diff = std::fabs(w.field.baseDensity(p) - plain);
            sw.set(false);
            if (diff > most) { most = diff; at = p; }
        });
        const auto dug = Dig(w.field, at, 2.0f);
        sw.set(true);
        size_t inside = 0, solid = 0;
        EachSample(b, [&](size_t, Vector3 p) {
            if (Vector3Distance(p, at) > 2.0f - 0.75f) return;
            ++inside; solid += w.field.density(p, dug.get()) >= ISO_LEVEL;
        });
        EXPECT_GT(inside, 0u);
        EXPECT_EQ(solid, 0u) << "y " << y;
    }
}

TEST(Stack, RockDetailGameSkyProbes) {
    World w;
    ASSERT_TRUE(w.baked);
    ChunkBlock b;
    ASSERT_TRUE(MarkedChunk(w, -60.0, b));
    Switch on(true);
    const TerrainDeltas none;
    Vector3 at{};
    float most = 0.0f;
    EachSample(b, [&](size_t, Vector3 p) {
        const float diff = std::fabs(w.field.baseDensity(p) - w.plain(p));
        if (diff > most) { most = diff; at = p; }
    });
    ASSERT_GT(most, 0.0f);
    EXPECT_TRUE(Same(w.field.probeDensity(at, &none, 1.0f), w.plain(at))) << "no edit: the plain ground";
    const auto dug = Dig(w.field, at, 1.5f);
    EXPECT_TRUE(Same(w.field.probeDensity(at, dug.get(), 1.0f), w.field.density(at, dug.get(), 1.0f))) << "at an edit: its ground";
}

namespace {
// The first solid point going down the radius at (x, y): where a stroke's ray would hit.
Vector3 Hit(const World& w, double x, double y) {
    const Vector3 s = w.surface(x, y), up = Vector3Normalize(s);
    for (float h = 1.5f; h > -1.5f; h -= 0.01f) {
        const Vector3 p = Vector3Add(s, Vector3Scale(up, h));
        if (w.field.baseDensity(p) >= ISO_LEVEL) return p;
    }
    return s;
}

// Points 0.125 m apart (the edit lattice's points and the midpoints) round c, out to `reach`.
template <class Fn> void EachRound(Vector3 c, float reach, Fn&& fn) {
    const float h = kVoxelSize * 0.5f;
    const int n = (int)std::ceil(reach / h);
    const Vector3 o = { std::round(c.x / h) * h, std::round(c.y / h) * h, std::round(c.z / h) * h };
    for (int z = -n; z <= n; ++z)
        for (int y = -n; y <= n; ++y)
            for (int x = -n; x <= n; ++x) fn(Vector3{ o.x + x * h, o.y + y * h, o.z + z * h });
}

struct Moved { // outside the stroke's radius
    size_t samples = 0, bits = 0, toAir = 0, toSolid = 0;
    float airFar = 0.0f, solidFar = 0.0f; // m beyond the radius
};

struct Vertex {
    float x, y, z;
    bool operator<(const Vertex& o) const { return std::memcmp(this, &o, sizeof o) < 0; }
};
// The chunk meshes of one level round c: the vertices in body-local coordinates, sorted.
std::vector<Vertex> Vertices(const PlanetField& f, const TerrainDeltas& d, Vector3 c, float reach, int level) {
    const float size = NodeKey{ level, 0, 0, 0 }.size();
    auto of = [&](float v) { return (int)std::floor(v / size); };
    std::vector<Vertex> out;
    for (int z = of(c.z - reach); z <= of(c.z + reach); ++z)
        for (int y = of(c.y - reach); y <= of(c.y + reach); ++y)
            for (int x = of(c.x - reach); x <= of(c.x + reach); ++x) {
                ChunkMeshData m;
                m.key = { level, x, y, z };
                BuildChunkMesh(f, d, m);
                const Vector3 o = m.key.origin();
                for (size_t v = 0; v + 2 < m.positions.size(); v += 3)
                    out.push_back({ o.x + m.positions[v], o.y + m.positions[v + 1], o.z + m.positions[v + 2] });
            }
    std::sort(out.begin(), out.end());
    return out;
}
// Vertices of `a` that `b` does not have (bit for bit) and that lie outside the radius: their count, and how far out.
void Only(const std::vector<Vertex>& a, const std::vector<Vertex>& b, Vector3 c, float radius, size_t& count, float& farthest) {
    for (const Vertex& v : a) {
        const float out = Vector3Distance({ v.x, v.y, v.z }, c) - radius;
        if (out <= 0.0f || std::binary_search(b.begin(), b.end(), v)) continue;
        ++count;
        farthest = std::max(farthest, out);
    }
}

size_t SaveLoadDiffers(const World& w, const TerrainDeltas& dug, Vector3 c, float reach, std::shared_ptr<const TerrainDeltas>& loaded) {
    const std::string dir = ::testing::TempDir() + "rockrim_save";
    MakeDirectory(dir.c_str());
    std::unordered_set<TerrainDeltas::Key> dirty;
    bool all = true;
    std::string to;
    EXPECT_GT(SaveRegionsFor(dug, dirty, all, to, 0, dir), 0);
    loaded = LoadRegionsFor(0, dir, dug.strokes);
    size_t differ = 0;
    for (float fp : { 0.0f, 1.0f, 2.0f, 4.0f })
        EachRound(c, reach, [&](Vector3 p) { differ += !Same(w.field.density(p, &dug, fp), w.field.density(p, loaded.get(), fp)); });
    return differ;
}
}

// An older dig (made with the switch off or on) is the same ground bit for bit after saving and loading.
TEST(Stack, RockDetailGameSaveLoad) {
    World w;
    ASSERT_TRUE(w.baked);
    Switch sw(false);
    for (double y : { -60.0, 60.0 })
        for (bool old : { false, true }) { // dug with the switch on, off
            sw.set(true);
            const Vector3 c = Hit(w, 12.3, y);
            sw.set(!old);
            const auto dug = Dig(w.field, c, 1.2f);
            ASSERT_FALSE(dug->empty());
            sw.set(true);
            std::shared_ptr<const TerrainDeltas> loaded;
            EXPECT_EQ(SaveLoadDiffers(w, *dug, c, 3.0f, loaded), 0u) << "y " << y << " old " << old;
            for (int level : { 0, 3 }) {
                const std::vector<Vertex> a = Vertices(w.field, *dug, c, 2.0f, level), b = Vertices(w.field, *loaded, c, 2.0f, level);
                EXPECT_FALSE(a.empty());
                EXPECT_TRUE(a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(Vertex)) == 0) << "mesh level " << level;
            }
        }
}

// What one stroke changes OUTSIDE its radius: the switch off (control), on, and a dig made with it off read with it on.
// A new dig with it on moves no more than a plain one (count within 2 %, reach within 0.02 m), at every footprint and in
// the level-0 mesh. The older dig is printed only: its stored difference does not say which ground it was made on.
// "Before" is the same node with the detail and without the edit: where the edit lies a node of any footprint reads the
// detail, so that is not counted as the stroke's change (counted against the plain ground, 2 and 4 m miss the lines).
TEST(Stack, RockDetailGameRim) {
    World w;
    ASSERT_TRUE(w.baked);
    Switch sw(false);
    const float fps[] = { 0.0f, 1.0f, 2.0f, 4.0f };
    const int levels[] = { 0, 1, 2, 3, 4 };
    const char* names[] = { "plain dig, switch off", "dig and read, switch on", "dug off, read on" };
    const float radius = 1.2f;
    Moved moved[3][4];
    size_t gone[3][5] = {}, born[3][5] = {};
    float goneFar[3][5] = {}, bornFar[3][5] = {};
    const TerrainDeltas none;
    for (double y : { -60.0, 60.0 })
        for (double x : { -41.3, -23.7, -8.2, 3.9, 17.6, 31.1 }) {
            sw.set(true);
            const Vector3 c = Hit(w, x, y);
            for (int run = 0; run < 3; ++run) {
                sw.set(run == 1);
                const auto dug = Dig(w.field, c, radius);
                sw.set(run != 0);
                for (int f = 0; f < 4; ++f) {
                    Moved& m = moved[run][f];
                    EachRound(c, radius + 2.0f, [&](Vector3 p) {
                        const float out = Vector3Distance(p, c) - radius;
                        if (out <= 0.0f) return;
                        const float before = dug->sample(p) != 0.0f ? w.field.baseDensity(p) : w.field.density(p, &none, fps[f]);
                        const float after = w.field.density(p, dug.get(), fps[f]);
                        ++m.samples;
                        m.bits += !Same(before, after);
                        if (before >= ISO_LEVEL && after < ISO_LEVEL) { ++m.toAir; m.airFar = std::max(m.airFar, out); }
                        if (before < ISO_LEVEL && after >= ISO_LEVEL) { ++m.toSolid; m.solidFar = std::max(m.solidFar, out); }
                    });
                }
                for (int l : levels) {
                    const float reach = radius + 2.0f * NodeKey{ l, 0, 0, 0 }.stride() + 1.0f;
                    const std::vector<Vertex> before = Vertices(w.field, none, c, reach, l), after = Vertices(w.field, *dug, c, reach, l);
                    Only(before, after, c, radius, gone[run][l], goneFar[run][l]);
                    Only(after, before, c, radius, born[run][l], bornFar[run][l]);
                }
            }
        }
    for (int run = 0; run < 3; ++run) {
        printf("rim, %s (12 strokes of %.1f m, outside the radius)\n", names[run], radius);
        for (int f = 0; f < 4; ++f) {
            const Moved& m = moved[run][f];
            printf("  footprint %.0f m: %zu samples, %zu other bits, solid->air %zu (to %.3f m out), air->solid %zu (to %.3f m out)\n",
                   fps[f], m.samples, m.bits, m.toAir, m.airFar, m.toSolid, m.solidFar);
        }
        for (int l : levels)
            printf("  mesh level %d (stride %.2f m): vertices gone %zu (to %.3f m out), new %zu (to %.3f m out)\n",
                   l, NodeKey{ l, 0, 0, 0 }.stride(), gone[run][l], goneFar[run][l], born[run][l], bornFar[run][l]);
    }
    auto noWorse = [](size_t count, float far, size_t plain, float plainFar, const std::string& what) {
        EXPECT_LE((double)count, 1.02 * (double)plain) << what;
        EXPECT_LE(far, plainFar + 0.02f) << what;
    };
    for (int f = 0; f < 4; ++f) {
        const Moved &m = moved[1][f], &plain = moved[0][f];
        const std::string at = "footprint " + std::to_string((int)fps[f]);
        noWorse(m.toAir, m.airFar, plain.toAir, plain.airFar, at + ", to air");
        noWorse(m.toSolid, m.solidFar, plain.toSolid, plain.solidFar, at + ", to solid");
    }
    noWorse(gone[1][0], goneFar[1][0], gone[0][0], goneFar[0][0], "mesh level 0, vertices gone");
    noWorse(born[1][0], bornFar[1][0], born[0][0], bornFar[0][0], "mesh level 0, vertices new");
}

// Nodes of one level side by side mesh their shared cell alike round a dig: no crack or step where one of them reads the
// rock detail at the edit. Vertices on the samples' grid edges (skirts left out), switch off (control) and on.
TEST(Stack, RockDetailGameFarBorders) {
    World w;
    ASSERT_TRUE(w.baked);
    Switch sw(false);
    size_t cells[2][3] = {}, differ[2][3] = {};
    for (double y : { -60.0, 60.0 })
        for (double x : { -41.3, -23.7, -8.2, 3.9, 17.6, 31.1 })
            for (float radius : { 1.2f, 5.0f }) {
                sw.set(true);
                const Vector3 c = Hit(w, x, y);
                for (int run = 0; run < 2; ++run) {
                    sw.set(run == 1);
                    const auto dug = Dig(w.field, c, radius);
                    for (int l = 0; l < 3; ++l) {
                        const NodeKey first{ l + 3, 0, 0, 0 }; // 2, 4 and 8 m: the levels without the detail
                        const float size = first.size(), stride = first.stride();
                        const int at[3] = { (int)std::floor(c.x / size), (int)std::floor(c.y / size), (int)std::floor(c.z / size) };
                        std::vector<float> mesh[3][3][3];
                        for (int i = 0; i < 27; ++i) {
                            ChunkMeshData m;
                            m.key = { l + 3, at[0] + i % 3 - 1, at[1] + i / 3 % 3 - 1, at[2] + i / 9 - 1 };
                            BuildChunkMesh(w.field, *dug, m);
                            mesh[i % 3][i / 3 % 3][i / 9] = m.positions;
                        }
                        // The shared cell of the pair along `axis`, in the farther node's coordinates.
                        auto shared = [&](const std::vector<float>& p, int axis, float shift) {
                            std::vector<Vector3> out;
                            for (size_t v = 0; v + 2 < p.size(); v += 3) {
                                float q[3] = { p[v], p[v + 1], p[v + 2] };
                                q[axis] -= shift;
                                int onGrid = 0;
                                for (float a : q) onGrid += std::fabs(a / stride - std::round(a / stride)) < 1e-4f;
                                if (onGrid >= 2 && q[axis] > -1e-3f && q[axis] < stride + 1e-3f) out.push_back({ q[0], q[1], q[2] });
                            }
                            return out;
                        };
                        for (int axis = 0; axis < 3; ++axis)
                            for (int i = 0; i < 27; ++i) {
                                int k[3] = { i % 3, i / 3 % 3, i / 9 };
                                if (k[axis] == 2) continue;
                                const std::vector<float>& lower = mesh[k[0]][k[1]][k[2]];
                                ++k[axis];
                                const std::vector<float>& upper = mesh[k[0]][k[1]][k[2]];
                                const std::vector<Vector3> a = shared(lower, axis, size), b = shared(upper, axis, 0.0f);
                                size_t lone = 0;
                                for (const auto* pair : { &a, &b }) {
                                    const auto& other = pair == &a ? b : a;
                                    for (const Vector3& v : *pair)
                                        lone += std::none_of(other.begin(), other.end(), [&](const Vector3& o) { return Vector3Distance(v, o) < 2e-3f; });
                                }
                                cells[run][l] += a.size() + b.size();
                                if (lone && differ[run][l] == 0)
                                    printf("far border, switch %s, stride %.0f m: first difference at file x %.1f y %.1f, dig %.1f m, axis %d\n",
                                           run ? "on" : "off", stride, x, y, radius, axis);
                                differ[run][l] += lone;
                            }
                    }
                }
            }
    for (int l = 0; l < 3; ++l) {
        printf("far border, stride %d m: off %zu of %zu shared vertices without a partner, on %zu of %zu\n",
               2 << l, differ[0][l], cells[0][l], differ[1][l], cells[1][l]);
        EXPECT_GT(cells[1][l], 0u);
        EXPECT_LE(differ[1][l], differ[0][l]) << "stride " << (2 << l);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS

#ifdef RAYLIBGAME_UNIT_TESTS
// Probe, never merged: CPU pictures of the 2 m nodes round a dig, edit absent and present.
TEST(Stack, RockDetailRimPicture) {
    World w;
    ASSERT_TRUE(w.baked);
    Switch sw(true);
    MakeDirectory("/cache/rim-pic-2516");
    const double x = -8.2, y = -60.0;
    const Vector3 c = Hit(w, x, y);
    const Vector3 ex = Vector3Subtract(w.surface(x + 1, y), w.surface(x - 1, y)), ey = Vector3Subtract(w.surface(x, y + 1), w.surface(x, y - 1));
    Vector3 n = Vector3Normalize(Vector3CrossProduct(ex, ey));
    if (Vector3DotProduct(n, c) < 0) n = Vector3Negate(n);
    const Vector3 up = Vector3Normalize(ex), right = Vector3Normalize(Vector3CrossProduct(up, n));
    const float size = NodeKey{ 3, 0, 0, 0 }.size(), dist = 2.5f * size; // world.h lodFactor
    const Vector3 eye = Vector3Add(c, Vector3Scale(n, dist));
    const Vector3 light = Vector3Normalize(Vector3Add(Vector3Add(n, Vector3Scale(up, 0.9f)), Vector3Scale(right, 0.9f)));
    printf("rim picture: node size %.0f m, stride %.0f m, camera %.0f m off the face\n", size, NodeKey{ 3, 0, 0, 0 }.stride(), dist);
    const auto dug = Dig(w.field, c, 1.2f);
    const TerrainDeltas none;
    const int W = 960, H = 720;
    const float fovs[] = { 60.0f, 8.0f };
    std::vector<unsigned char> img[2][2];
    std::vector<Vertex> verts[2];
    for (int e = 0; e < 2; ++e) {
        std::vector<float> depth[2];
        for (int v = 0; v < 2; ++v) { img[e][v].assign((size_t)W * H, 20); depth[v].assign((size_t)W * H, 1e30f); }
        int at[3] = { (int)std::floor(c.x / size), (int)std::floor(c.y / size), (int)std::floor(c.z / size) };
        for (int i = 0; i < 125; ++i) {
            ChunkMeshData m;
            m.key = { 3, at[0] + i % 5 - 2, at[1] + i / 5 % 5 - 2, at[2] + i / 25 - 2 };
            BuildChunkMesh(w.field, e ? *dug : none, m);
            const Vector3 o = m.key.origin();
            auto pos = [&](size_t k) { return Vector3{ o.x + m.positions[3 * k], o.y + m.positions[3 * k + 1], o.z + m.positions[3 * k + 2] }; };
            for (size_t k = 0; 3 * k + 2 < m.positions.size(); ++k) { const Vector3 p = pos(k); verts[e].push_back({ p.x, p.y, p.z }); }
            for (size_t t = 0; t + 2 < m.indices.size(); t += 3) {
                const Vector3 p[3] = { pos(m.indices[t]), pos(m.indices[t + 1]), pos(m.indices[t + 2]) };
                Vector3 fn = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(p[1], p[0]), Vector3Subtract(p[2], p[0])));
                if (Vector3DotProduct(fn, Vector3Subtract(eye, p[0])) < 0) fn = Vector3Negate(fn);
                const unsigned char shade = (unsigned char)(40 + 200 * std::max(0.0f, Vector3DotProduct(fn, light)));
                for (int v = 0; v < 2; ++v) {
                    const float f = 0.5f * H / std::tan(fovs[v] * DEG2RAD * 0.5f);
                    float sx[3], sy[3], sz[3];
                    bool front = true;
                    for (int q = 0; q < 3; ++q) {
                        const Vector3 d = Vector3Subtract(p[q], eye);
                        sz[q] = -Vector3DotProduct(d, n);
                        if (sz[q] < 1.0f) { front = false; break; }
                        sx[q] = W * 0.5f + f * Vector3DotProduct(d, right) / sz[q];
                        sy[q] = H * 0.5f - f * Vector3DotProduct(d, up) / sz[q];
                    }
                    if (!front) continue;
                    const float area = (sx[1] - sx[0]) * (sy[2] - sy[0]) - (sx[2] - sx[0]) * (sy[1] - sy[0]);
                    if (std::fabs(area) < 1e-6f) continue;
                    const int x0 = std::max(0, (int)std::floor(std::min({ sx[0], sx[1], sx[2] }))), x1 = std::min(W - 1, (int)std::ceil(std::max({ sx[0], sx[1], sx[2] })));
                    const int y0 = std::max(0, (int)std::floor(std::min({ sy[0], sy[1], sy[2] }))), y1 = std::min(H - 1, (int)std::ceil(std::max({ sy[0], sy[1], sy[2] })));
                    for (int py = y0; py <= y1; ++py)
                        for (int px = x0; px <= x1; ++px) {
                            const float cx = px + 0.5f, cy = py + 0.5f;
                            const float b1 = ((cx - sx[0]) * (sy[2] - sy[0]) - (sx[2] - sx[0]) * (cy - sy[0])) / area;
                            const float b2 = ((sx[1] - sx[0]) * (cy - sy[0]) - (cx - sx[0]) * (sy[1] - sy[0])) / area;
                            if (b1 < -1e-4f || b2 < -1e-4f || b1 + b2 > 1.0001f) continue;
                            const float z = 1.0f / ((1 - b1 - b2) / sz[0] + b1 / sz[1] + b2 / sz[2]);
                            const size_t px_i = (size_t)py * W + px;
                            if (z < depth[v][px_i]) { depth[v][px_i] = z; img[e][v][px_i] = shade; }
                        }
                }
            }
        }
        std::sort(verts[e].begin(), verts[e].end());
        for (int v = 0; v < 2; ++v) {
            const std::string path = std::string("/cache/rim-pic-2516/") + (e ? "present" : "absent") + (v ? "-zoom" : "") + ".pgm";
            FILE* f = fopen(path.c_str(), "wb");
            ASSERT_TRUE(f);
            fprintf(f, "P5\n%d %d\n255\n", W, H);
            fwrite(img[e][v].data(), 1, img[e][v].size(), f);
            fclose(f);
        }
    }
    for (int e = 0; e < 2; ++e) {
        size_t count = 0;
        float far = 0;
        for (const Vertex& v : verts[e])
            if (!std::binary_search(verts[1 - e].begin(), verts[1 - e].end(), v)) { ++count; far = std::max(far, Vector3Distance({ v.x, v.y, v.z }, c)); }
        printf("rim picture: vertices only in %s: %zu of %zu, farthest %.2f m from the dig's centre\n", e ? "present" : "absent", count, verts[e].size(), far);
    }
    for (int v = 0; v < 2; ++v) {
        size_t differ = 0;
        for (size_t i = 0; i < img[0][v].size(); ++i) differ += img[0][v][i] != img[1][v][i];
        printf("rim picture: fov %.0f: %zu pixels differ\n", fovs[v], differ);
    }
}
#endif
