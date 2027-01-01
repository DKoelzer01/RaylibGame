// (#2516) The preview world's block path gives the bits of the single samples. The world is a file written here.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "bakedpreview.h"
#include "voxel.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

TEST(Stack, PreviewBlockIsTheSingleSamples) {
    // one 5 m grid, a ramp of slope 1.5, a cavity under its middle
    constexpr int kNodes = 101, kCell = 5, kFrom = -250;
    constexpr float kRadius = 60000.0f;
    const std::string path = ::testing::TempDir() + "preview_block.rgbp";
    bakedfile::Header head;
    head.seqSteps = 1; head.seqTall = 1; head.grids = 1; head.gaps = 1;
    const bakedfile::Grid grid = { kFrom, kFrom, kCell, kNodes, kNodes };
    const size_t n = (size_t)kNodes * kNodes;
    std::vector<int32_t> h(n), water(n, bakedfile::kNoLevel), bed(n, 0);
    const std::vector<uint8_t> seq(n, 0);
    const std::vector<int8_t> massive(n, 1);
    for (size_t k = 0; k < n; ++k) h[k] = 500000 + (kFrom + (int)(k % kNodes) * kCell) * 1500;
    const bakedfile::Gap gap = { 50, 50, 496000, 498000 };
    const uint8_t beds = 0;
    FILE* f = fopen(path.c_str(), "wb");
    ASSERT_TRUE(f);
    fwrite(&head, sizeof head, 1, f); fwrite(&beds, 1, 1, f); fwrite(&grid, sizeof grid, 1, f);
    fwrite(h.data(), 4, n, f); fwrite(water.data(), 4, n, f); fwrite(bed.data(), 4, n, f);
    fwrite(seq.data(), 1, n, f); fwrite(massive.data(), 1, n, f); fwrite(&gap, sizeof gap, 1, f);
    fclose(f);
    std::string error;
    const auto baked = BakedPreview::Load(path, error);
    ASSERT_TRUE(baked) << error;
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
#endif // RAYLIBGAME_UNIT_TESTS
