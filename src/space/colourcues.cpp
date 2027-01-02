#include "colourcues.h"

#include <algorithm>
#include <cmath>

MiniMark UiCue_MiniMarkOf(bool hostile, bool wild) { return hostile ? MiniMark::Triangle : wild ? MiniMark::Diamond : MiniMark::Dot; }

int UiCue_RarityPips(int rarity) { return std::clamp(rarity, 0, 5); }

std::vector<UiDash> UiCue_Dashes(float travelled, float length, float on, float off) {
    std::vector<UiDash> out;
    const float period = on + off;
    if (!(length > 0.0f) || !(on > 0.0f) || !(period > 0.0f)) return out;
    for (float start = -fmodf(std::max(travelled, 0.0f), period); start < length; start += period) {
        const float from = std::max(start, 0.0f), to = std::min(start + on, length);
        if (to > from) out.push_back({ from, to });
    }
    return out;
}

Color UiCue_LabelShadow() { return { 0, 0, 0, 220 }; }
std::array<Vector2, 8> UiCue_LabelShadowOffsets() {
    return { { { -1, -1 }, { 0, -1 }, { 1, -1 }, { -1, 0 }, { 1, 0 }, { -1, 1 }, { 0, 1 }, { 1, 1 } } };
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "blueprint.h"
#include "plots.h"

TEST(UiCue, EachCreatureKindHasItsOwnMinimapMark) {
    EXPECT_EQ(UiCue_MiniMarkOf(true, false), MiniMark::Triangle);
    EXPECT_EQ(UiCue_MiniMarkOf(true, true), MiniMark::Triangle) << "hostile wins";
    EXPECT_EQ(UiCue_MiniMarkOf(false, true), MiniMark::Diamond);
    EXPECT_EQ(UiCue_MiniMarkOf(false, false), MiniMark::Dot);
}

TEST(UiCue, RarityPipsCountTheStepsAboveCommon) {
    EXPECT_EQ(UiCue_RarityPips(0), 0);
    for (int r = 1; r <= 5; ++r) EXPECT_EQ(UiCue_RarityPips(r), r);
    EXPECT_EQ(UiCue_RarityPips(-1), 0);
    EXPECT_EQ(UiCue_RarityPips(9), 5);
}

TEST(UiCue, DashesCarryOverFromSegmentToSegment) {
    const std::vector<UiDash> whole = UiCue_Dashes(0.0f, 30.0f, 6.0f, 4.0f);
    ASSERT_EQ(whole.size(), 3u);
    EXPECT_FLOAT_EQ(whole[1].from, 10.0f);
    EXPECT_FLOAT_EQ(whole[1].to, 16.0f);
    // The same line in 2 px segments draws the same 18 px, though no segment is as long as a dash.
    float drawn = 0.0f;
    for (int i = 0; i < 15; ++i)
        for (const UiDash& d : UiCue_Dashes(2.0f * i, 2.0f, 6.0f, 4.0f)) drawn += d.to - d.from;
    EXPECT_NEAR(drawn, 18.0f, 1e-3f);
    EXPECT_TRUE(UiCue_Dashes(7.0f, 2.0f, 6.0f, 4.0f).empty()) << "inside a gap";
    EXPECT_TRUE(UiCue_Dashes(0.0f, 0.0f).empty());
}

TEST(UiCue, TheLabelShadowIsDarkAndOnEverySide) {
    EXPECT_GE(UiCue_LabelShadow().a, 160);
    EXPECT_EQ(UiCue_LabelShadow().r + UiCue_LabelShadow().g + UiCue_LabelShadow().b, 0);
    int left = 0, right = 0, above = 0, below = 0;
    for (const Vector2& o : UiCue_LabelShadowOffsets()) { left += o.x < 0; right += o.x > 0; above += o.y < 0; below += o.y > 0; }
    EXPECT_GT(left, 0);
    EXPECT_GT(right, 0);
    EXPECT_GT(above, 0);
    EXPECT_GT(below, 0);
}

// The blueprint preview is crossed only where placing it would place nothing: every one of its parts is taken.
TEST(UiCue, ABlueprintFitsWhileAnyOfItsPartsCanGoThere) {
    Blueprint bp;
    bp.parts.push_back({ PartType::Cube, { 0, 0, 0 }, 0, 0 });
    bp.parts.push_back({ PartType::Cube, { 1, 0, 0 }, 0, 0 });
    Plot plot;
    EXPECT_TRUE(Blueprint_Fits(plot, bp, { 0, 0, 0 }));
    ASSERT_GE(plot.place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_TRUE(Blueprint_Fits(plot, bp, { 0, 0, 0 })) << "one cell still free";
    ASSERT_GE(plot.place({ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 0);
    EXPECT_FALSE(Blueprint_Fits(plot, bp, { 0, 0, 0 }));
    EXPECT_TRUE(Blueprint_Fits(plot, bp, { 0, 1, 0 }));
}
#endif
