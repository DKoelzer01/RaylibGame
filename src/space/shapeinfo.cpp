#include "shapeinfo.h"
#include <algorithm>
#include <cstdio>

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

// kCellSize = 0.5 m per plot cell (plots.h): bounding box in metres plus per-piece cost, one panel line.
static std::string Fmt(float m) { // metres, no decimals when whole
    char b[16];
    snprintf(b, sizeof(b), "%.1f", m);
    std::string s = b;
    if (s.size() > 1 && s.compare(s.size() - 2, 2, ".0") == 0) s.erase(s.size() - 2);
    return s;
}

std::string Line(PartType t, int material) {
    const Info i = Of(t, material);
    return Fmt(i.cells.x * kCellSize) + " x " + Fmt(i.cells.y * kCellSize) + " x " + Fmt(i.cells.z * kCellSize)
         + ", cost " + std::to_string(i.cost) + " " + i.item;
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

TEST(ShapeInfo, LineText) { // panel text: metres x metres x metres, cost N item
    EXPECT_EQ(ShapeInfo::Line(PartType::Block, 0), "1 x 1 x 1, cost 4 stone_brick");
    EXPECT_EQ(ShapeInfo::Line(PartType::Beam2, 6), "0.5 x 0.5 x 1, cost 2 oak_planks");
    EXPECT_EQ(ShapeInfo::Line(PartType::Slab, 0), "0.5 x 0.5 x 0.5, cost 1 stone_brick");
}
#endif // RAYLIBGAME_UNIT_TESTS
