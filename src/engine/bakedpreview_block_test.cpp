// (#2516) The preview world's block path gives the bits of the single samples. The world is a file written here.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "bakedpreview.h"
#include "voxel.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {
constexpr float kRadius = 60000.0f;

// one 5 m grid, a ramp of slope 1.5 (500 m high at the origin), a cavity under its middle, and the given passage bricks
std::shared_ptr<const BakedPreview> RampWorld(const char* name, const std::vector<bakedfile::Brick>& bricks) {
    constexpr int kNodes = 101, kCell = 5, kFrom = -250;
    const std::string path = ::testing::TempDir() + name;
    bakedfile::Header head;
    head.seqSteps = 1; head.seqTall = 1; head.grids = 1; head.gaps = 1; head.bricks = (int32_t)bricks.size();
    const bakedfile::Grid grid = { kFrom, kFrom, kCell, kNodes, kNodes };
    const size_t n = (size_t)kNodes * kNodes;
    std::vector<int32_t> h(n), water(n, bakedfile::kNoLevel), bed(n, 0);
    const std::vector<uint8_t> seq(n, 0);
    const std::vector<int8_t> massive(n, 1);
    for (size_t k = 0; k < n; ++k) h[k] = 500000 + (kFrom + (int)(k % kNodes) * kCell) * 1500;
    const bakedfile::Gap gap = { 50, 50, 496000, 498000 };
    const uint8_t beds = 0;
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return nullptr;
    fwrite(&head, sizeof head, 1, f); fwrite(&beds, 1, 1, f); fwrite(&grid, sizeof grid, 1, f);
    fwrite(h.data(), 4, n, f); fwrite(water.data(), 4, n, f); fwrite(bed.data(), 4, n, f);
    fwrite(seq.data(), 1, n, f); fwrite(massive.data(), 1, n, f); fwrite(&gap, sizeof gap, 1, f);
    fwrite(bricks.data(), sizeof(bakedfile::Brick), bricks.size(), f);
    fclose(f);
    std::string error;
    const auto baked = BakedPreview::Load(path, error);
    EXPECT_TRUE(baked) << error;
    return baked;
}
} // namespace

TEST(Stack, PreviewBlockIsTheSingleSamples) {
    const auto baked = RampWorld("preview_block.rgbp", {});
    ASSERT_TRUE(baked);
    PlanetField field(1u, kRadius, false);
    field.setPreview(baked);

    const Vector3 dir = baked->toDir(0, 0, kRadius);
    const float ground = kRadius + baked->ground(dir, kRadius);
    // on the ground (the cavity is just under it), far above it and far below; a near block and a coarse one
    for (const float up : { -3.0f, 900.0f, -900.0f })
        for (const float stride : { 0.25f, 4.0f }) {
            const int S = 38;
            const float half = 0.5f * (S - 1) * stride;
            const Vector3 o = { dir.x * (ground + up) - half, dir.y * (ground + up) - half, dir.z * (ground + up) - half };
            std::vector<float> block((size_t)S * S * S);
            field.baseDensityBlock(o, stride, S, std::max(stride, 1.0f), block.data());
            size_t at = 0, differ = 0;
            for (int z = 0; z < S; ++z)
                for (int y = 0; y < S; ++y)
                    for (int x = 0; x < S; ++x, ++at) {
                        const float one = field.baseDensityLod({ o.x + x * stride, o.y + y * stride, o.z + z * stride }, std::max(stride, 1.0f));
                        differ += std::memcmp(&one, &block[at], sizeof one) != 0;
                    }
            EXPECT_EQ(differ, 0u) << "up " << up << " stride " << stride;
        }
}

// The same two paths where the passage's bricks cut: blocks round the ground at the origin, with bricks of air and of
// loose rock there. The second world without bricks shows that the bricks really change the samples compared.
TEST(Stack, PreviewBlockIsTheSingleSamplesInThePassage) {
    std::vector<bakedfile::Brick> bricks; // 4 m each, x and y -8..8 m, height 492..508 m
    for (int bz = 123; bz < 127; ++bz)
        for (int by = -2; by < 2; ++by)
            for (int bx = -2; bx < 2; ++bx) {
                bakedfile::Brick br{};
                br.x = bx; br.y = by; br.z = bz;
                for (int at = 0; at < 512; ++at) {
                    const int i = at & 7, j = (at >> 3) & 7, k = at >> 6;
                    br.air[at] = (int8_t)((i * 11 + j * 7 + k * 5 + bx * 3) % 49 - 24);
                    br.solid[at] = (int8_t)((i * 5 + j * 13 + k * 3 + by * 7) % 41 - 28);
                }
                bricks.push_back(br);
            }
    const auto baked = RampWorld("preview_passage.rgbp", bricks), plain = RampWorld("preview_plain.rgbp", {});
    ASSERT_TRUE(baked && plain);
    PlanetField field(1u, kRadius, false), without(1u, kRadius, false);
    field.setPreview(baked);
    without.setPreview(plain);

    const Vector3 dir = baked->toDir(0, 0, kRadius);
    const float ground = kRadius + baked->ground(dir, kRadius);
    size_t samples = 0, inBrick = 0, changed = 0, differ = 0;
    for (const float up : { -3.0f, 0.0f, 3.0f })
        for (const float stride : { 0.25f, 0.5f, 1.0f }) {
            const int S = 38;
            const float half = 0.5f * (S - 1) * stride;
            const Vector3 o = { dir.x * (ground + up) - half, dir.y * (ground + up) - half, dir.z * (ground + up) - half };
            const float lod = std::max(stride, 1.0f);
            std::vector<float> block((size_t)S * S * S);
            field.baseDensityBlock(o, stride, S, lod, block.data());
            size_t at = 0;
            for (int z = 0; z < S; ++z)
                for (int y = 0; y < S; ++y)
                    for (int x = 0; x < S; ++x, ++at) {
                        const Vector3 p = { o.x + x * stride, o.y + y * stride, o.z + z * stride };
                        const float one = field.baseDensityLod(p, lod), bare = without.baseDensityLod(p, lod);
                        differ += std::memcmp(&one, &block[at], sizeof one) != 0;
                        changed += std::memcmp(&one, &bare, sizeof one) != 0;
                        const float d = std::sqrt(p.x * p.x + p.y * p.y + p.z * p.z);
                        double sx, sy;
                        baked->toStack({ p.x / d, p.y / d, p.z / d }, kRadius, sx, sy);
                        inBrick += sx >= -8 && sx < 8 && sy >= -8 && sy < 8 && d - kRadius >= 492 && d - kRadius < 508;
                        ++samples;
                    }
        }
    std::printf("passage: %zu samples, %zu in a passage brick, %zu changed by the bricks, %zu differ between block and single\n",
                samples, inBrick, changed, differ);
    EXPECT_GT(inBrick, 0u);
    EXPECT_GT(changed, 0u);
    EXPECT_EQ(differ, 0u);
}
#endif // RAYLIBGAME_UNIT_TESTS
