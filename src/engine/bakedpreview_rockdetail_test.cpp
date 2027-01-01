// (#2516) Rock detail in the preview world, behind its switch: mesh and collision, edits, digging, probes. The world is a
// file written here: one 5 m grid, a ramp of slope 1.5; south of y = 0 massive granite, north of it layered (bed
// sequence 42, whose sandstone is 40 m thick: a node needs hard rock over three nodes of height to be marked).
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "bakedpreview.h"
#include "voxel.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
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
#endif // RAYLIBGAME_UNIT_TESTS
