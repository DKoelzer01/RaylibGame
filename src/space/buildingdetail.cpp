// Building detail (#3731): unit tests.
#include "buildingdetail.h"

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <vector>

TEST(BuildingDetail, OrientScanFacesEveryOutward) {
    for (PartType type : { PartType::Panel, PartType::Post }) {
        for (const Int3& outward : { Int3{ 1, 0, 0 }, Int3{ -1, 0, 0 }, Int3{ 0, 0, 1 }, Int3{ 0, 0, -1 } }) {
            const int o = DetailOrient(type, outward);
            std::vector<std::pair<Int3, CellShape>> footprint;
            Plot::Footprint(Part{ type, { 0, 0, 0 }, (uint8_t)o, 0 }, footprint);
            ASSERT_EQ(footprint.size(), 1u);
            const CellShape shape = footprint[0].second;
            bool foundWallSide = false;
            for (int i = 0; i < shape.planes; ++i) {
                const bool sameAsOutward = std::fabs(shape.n[i].x - (float)outward.x) < 1e-6f
                                        && std::fabs(shape.n[i].y - (float)outward.y) < 1e-6f
                                        && std::fabs(shape.n[i].z - (float)outward.z) < 1e-6f;
                if (sameAsOutward) {
                    EXPECT_FLOAT_EQ(std::fabs(shape.d[i]), 0.5f);
                    foundWallSide = true;
                }
                if (type == PartType::Post) {
                    EXPECT_LT(std::fabs(shape.n[i].y), 1e-6f);
                }
            }
            EXPECT_TRUE(foundWallSide);
        }
    }
}

TEST(BuildingDetail, PostsAtSpacingAndAtTheLastCell) {
    {
        WallRun run{ {0,0,0}, 0, 7, 2, {0,0,1} };
        auto parts = BuildingDetail_Frame(run);
        ASSERT_EQ(parts.size(), 20u);

        // Posts: i = 0, 5 and the last cell 6, y = 0..1 (2 height cells -> 6 posts total)
        // Beams: i = 0..6, y = 2 (kFrameRowCells = 1 cell above the last ground post cell y = 1)
        // Eaves: i = 0..6, y = 2 (kEaveRowCells = 2 cells outward on the frame row)
        const std::vector<std::pair<Int3, PartType>> expectedPosts = {
            { {0,0,1}, PartType::Post }, { {0,1,1}, PartType::Post },
            { {5,0,1}, PartType::Post }, { {5,1,1}, PartType::Post },
            { {6,0,1}, PartType::Post }, { {6,1,1}, PartType::Post }
        };
        std::vector<std::pair<Int3, PartType>> expectedBeams;
        for (int i = 0; i <= 6; ++i) expectedBeams.push_back({ {i,2,1}, PartType::Panel });
        std::vector<std::pair<Int3, PartType>> expectedEaves;
        for (int i = 0; i <= 6; ++i) expectedEaves.push_back({ {i,2,2}, PartType::Panel });

        std::vector<std::pair<Int3, PartType>> expected = expectedPosts;
        expected.insert(expected.end(), expectedBeams.begin(), expectedBeams.end());
        expected.insert(expected.end(), expectedEaves.begin(), expectedEaves.end());

        ASSERT_EQ(parts.size(), expected.size());
        for (size_t i = 0; i < expected.size(); ++i) {
            ASSERT_EQ(parts[i].type, expected[i].second);
            std::vector<std::pair<Int3, CellShape>> footprint;
            Plot::Footprint(parts[i], footprint);
            ASSERT_EQ(footprint.size(), 1u);
            ASSERT_EQ(footprint[0].first, expected[i].first);
        }
    }
    {
        WallRun run{ {0,0,0}, 0, 11, 1, {0,0,1} };
        auto parts = BuildingDetail_Frame(run);
        ASSERT_EQ(parts.size(), 25u);

        // Post columns: i = 0, 5 and 10 (last cell reached by spacing, no duplicate)
        // 3 posts + 11 beams + 11 eaves = 25 parts
        const std::vector<Int3> expectedPostCells = { {0,0,1}, {5,0,1}, {10,0,1} };
        size_t partIndex = 0;
        for (const Int3& cell : expectedPostCells) {
            ASSERT_EQ(parts[partIndex].type, PartType::Post);
            std::vector<std::pair<Int3, CellShape>> footprint;
            Plot::Footprint(parts[partIndex], footprint);
            ASSERT_EQ(footprint.size(), 1u);
            ASSERT_EQ(footprint[0].first, cell);
            ++partIndex;
        }
        ASSERT_EQ(partIndex, 3u);
    }
}

TEST(BuildingDetail, DegenerateRunsGiveNoPieces) {
    EXPECT_TRUE(BuildingDetail_Frame(WallRun{ {0,0,0}, 0, 0, 3, {0,0,1} }).empty());
    EXPECT_TRUE(BuildingDetail_Frame(WallRun{ {0,0,0}, 0, 5, 0, {0,0,1} }).empty());
    EXPECT_TRUE(BuildingDetail_Frame(WallRun{ {0,0,0}, 0, -1, 2, {0,0,1} }).empty());
    EXPECT_TRUE(BuildingDetail_Frame(WallRun{ {0,0,0}, 0, 5, -2, {0,0,1} }).empty());
}

TEST(BuildingDetail, FrameStandsProudOfTheWall) {
    WallRun run{ {0,0,0}, 0, 7, 3, {0,0,1} };
    auto parts = BuildingDetail_Frame(run);
    // Final design: 3 post columns (i = 0, 5, last cell 6) x height 3 = 9 posts + 7 beams + 7 eaves = 23.
    ASSERT_EQ(parts.size(), 23u);
    
    // Posts: i = 0, 5, last cell 6, each y = 0..2 (3 columns x 3 = 9 posts)
    // Part 0: Post at (0,0,1) with orient 0
    ASSERT_EQ(parts[0].type, PartType::Post);
    std::vector<std::pair<Int3, CellShape>> fp0;
    Plot::Footprint(parts[0], fp0);
    ASSERT_EQ(fp0.size(), 1u);
    ASSERT_EQ(fp0[0].first, (Int3{0,0,1}));
    ASSERT_EQ(parts[0].orient, 0);
    CellShape shape0 = fp0[0].second;
    ASSERT_EQ(shape0.planes, 2);
    EXPECT_FLOAT_EQ(shape0.n[0].x, 1.0f);
    EXPECT_FLOAT_EQ(shape0.n[0].y, 0.0f);
    EXPECT_FLOAT_EQ(shape0.n[0].z, 0.0f);
    EXPECT_FLOAT_EQ(shape0.d[0], 0.5f);
    EXPECT_FLOAT_EQ(shape0.n[1].x, 0.0f);
    EXPECT_FLOAT_EQ(shape0.n[1].y, 0.0f);
    EXPECT_FLOAT_EQ(shape0.n[1].z, 1.0f);
    EXPECT_FLOAT_EQ(shape0.d[1], 0.5f);
    
    // Part 9: Panel (first beam) at (0,3,1) with orient 12 (9 posts come first)
    ASSERT_EQ(parts[9].type, PartType::Panel);
    std::vector<std::pair<Int3, CellShape>> fp9;
    Plot::Footprint(parts[9], fp9);
    ASSERT_EQ(fp9.size(), 1u);
    ASSERT_EQ(fp9[0].first, (Int3{0,3,1}));
    ASSERT_EQ(parts[9].orient, 12);
    CellShape shape9 = fp9[0].second;
    ASSERT_EQ(shape9.planes, 1);
    EXPECT_FLOAT_EQ(shape9.n[0].x, 0.0f);
    EXPECT_FLOAT_EQ(shape9.n[0].y, 0.0f);
    EXPECT_FLOAT_EQ(shape9.n[0].z, 1.0f);
    EXPECT_FLOAT_EQ(shape9.d[0], 0.5f);
}

TEST(BuildingDetail, NegativeOutwardFramesOnTheOtherSide) {
    WallRun run{ {0,0,0}, 2, 5, 2, {0,0,-1} };
    auto parts = BuildingDetail_Frame(run);
    // Final design: 2 post columns (i = 0, last cell 4) x height 2 = 4 posts + 5 beams + 5 eaves = 14.
    ASSERT_EQ(parts.size(), 14u);
    
    // Posts: i = 0, last cell 4, each y = 0..1 (2 columns x 2 = 4 posts)
    // Part 0: Post at (0,0,-1) with orient 2
    ASSERT_EQ(parts[0].type, PartType::Post);
    std::vector<std::pair<Int3, CellShape>> fp0;
    Plot::Footprint(parts[0], fp0);
    ASSERT_EQ(fp0.size(), 1u);
    ASSERT_EQ(fp0[0].first, (Int3{0,0,-1}));
    ASSERT_EQ(parts[0].orient, 2);
    CellShape shape0 = fp0[0].second;
    ASSERT_EQ(shape0.planes, 2);
    EXPECT_FLOAT_EQ(shape0.n[0].x, -1.0f);
    EXPECT_FLOAT_EQ(shape0.n[0].y, 0.0f);
    EXPECT_FLOAT_EQ(shape0.n[0].z, 0.0f);
    EXPECT_FLOAT_EQ(shape0.d[0], -0.5f);
    EXPECT_FLOAT_EQ(shape0.n[1].x, 0.0f);
    EXPECT_FLOAT_EQ(shape0.n[1].y, 0.0f);
    EXPECT_FLOAT_EQ(shape0.n[1].z, -1.0f);
    EXPECT_FLOAT_EQ(shape0.d[1], -0.5f);
    
    // Part 4: Panel (first beam) at (0,2,-1) with orient 14 (4 posts come first)
    ASSERT_EQ(parts[4].type, PartType::Panel);
    std::vector<std::pair<Int3, CellShape>> fp4;
    Plot::Footprint(parts[4], fp4);
    ASSERT_EQ(fp4.size(), 1u);
    ASSERT_EQ(fp4[0].first, (Int3{0,2,-1}));
    ASSERT_EQ(parts[4].orient, 14);
    CellShape shape4 = fp4[0].second;
    ASSERT_EQ(shape4.planes, 1);
    EXPECT_FLOAT_EQ(shape4.n[0].x, 0.0f);
    EXPECT_FLOAT_EQ(shape4.n[0].y, 0.0f);
    EXPECT_FLOAT_EQ(shape4.n[0].z, -1.0f);
    EXPECT_FLOAT_EQ(shape4.d[0], -0.5f);
}

#endif // RAYLIBGAME_UNIT_TESTS
