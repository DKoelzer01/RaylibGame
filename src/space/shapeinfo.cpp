#include "shapeinfo.h"
#include <algorithm>

namespace ShapeInfo {

Info Of(PartType t, int material) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(Part{ t, { 0, 0, 0 }, 0, (uint8_t)material }, fp); // identity orientation: part space
    Int3 lo = fp[0].first, hi = fp[0].first;
    for (const auto& c : fp) {
        lo = { (std::min)(lo.x, c.first.x), (std::min)(lo.y, c.first.y), (std::min)(lo.z, c.first.z) };
        hi = { (std::max)(hi.x, c.first.x), (std::max)(hi.y, c.first.y), (std::max)(hi.z, c.first.z) };
    }
    return Info{ { hi.x - lo.x + 1, hi.y - lo.y + 1, hi.z - lo.z + 1 }, PartCostCount(t), GetBuildMaterial(material).item };
}

} // namespace ShapeInfo

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(ShapeInfo, DimsCellsAndCost) { // bounding cells and per-piece cost, from the build tool's tables
    const ShapeInfo::Info b = ShapeInfo::Of(PartType::Block, 0);
    EXPECT_EQ(b.cells, (Int3{ 2, 2, 2 })); EXPECT_EQ(b.cost, 4); EXPECT_STREQ(b.item, "stone_brick");
    const ShapeInfo::Info e = ShapeInfo::Of(PartType::Beam2, 0);
    EXPECT_EQ(e.cells, (Int3{ 1, 1, 2 })); EXPECT_EQ(e.cost, 2);
    const ShapeInfo::Info p = ShapeInfo::Of(PartType::Pane2, 6); // 6 = oak planks
    EXPECT_EQ(p.cells, (Int3{ 2, 2, 1 })); EXPECT_EQ(p.cost, 1); EXPECT_STREQ(p.item, "oak_planks");
}
#endif // RAYLIBGAME_UNIT_TESTS
