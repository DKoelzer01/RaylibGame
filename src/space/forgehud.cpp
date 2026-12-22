#include "forgehud.h"
#include <algorithm>

int ForgeHud_PanelWidth(int widestTitlePx) { return std::max(kForgeHudMinW, widestTitlePx + 2 * kForgeHudPad); }

Rectangle ForgeHud_Union(Rectangle a, Rectangle b) {
    if (a.width <= 0) return b;
    if (b.width <= 0) return a;
    const float x = std::min(a.x, b.x), y = std::min(a.y, b.y);
    return { x, y, std::max(a.x + a.width, b.x + b.width) - x, std::max(a.y + a.height, b.y + b.height) - y };
}

Rectangle ForgeHud_PanelRect(float screenW, float screenH, float w, float h, Rectangle column, Rectangle aimPanel) {
    constexpr float edge = kForgeHudEdge;
    const auto clear = [&](const Rectangle& p) {
        for (const Rectangle& o : { column, aimPanel })
            if (o.width > 0 && p.x < o.x + o.width + edge && o.x < p.x + p.width + edge && p.y < o.y + o.height + edge && o.y < p.y + p.height + edge) return false;
        return true;
    };
    const Rectangle right{ screenW - kForgeHudMargin - w, (screenH - h) / 2, w, h };
    if (clear(right)) return right;
    if (column.width > 0) {
        const Rectangle below{ right.x, column.y + column.height + edge, w, h };
        if (below.y + h + edge <= screenH && clear(below)) return below;
        const Rectangle beside{ column.x - edge - w, right.y, w, h };
        if (beside.x >= screenW / 2 + edge && clear(beside)) return beside;
    }
    return { edge, std::max(edge, std::min(right.y, screenH - h - kForgeHudBottom)), w, h };
}

float ForgeHud_StackX(float usualX, Rectangle leftPanel) {
    return leftPanel.width > 0 ? leftPanel.x + leftPanel.width + kForgeHudEdge : usualX;
}

std::vector<std::string> ForgeHud_Wrap(const std::string& text, int maxW, const std::function<int(const std::string&)>& measure) {
    std::vector<std::string> rows;
    std::string row;
    const auto add = [&](const std::string& piece, const char* gap) {
        if (piece.empty()) return;
        if (!row.empty() && measure(row + gap + piece) <= maxW) { row += gap + piece; return; }
        if (!row.empty()) rows.push_back(row);
        row = piece;
    };
    for (size_t from = 0; from < text.size();) {
        size_t to = text.find("   ", from);
        if (to == std::string::npos) to = text.size();
        const std::string group = text.substr(from, to - from);
        if (measure(group) <= maxW) add(group, "   ");
        else for (size_t a = 0; a < group.size();) {
            size_t b = group.find(' ', a);
            if (b == std::string::npos) b = group.size();
            add(group.substr(a, b - a), a == 0 ? "   " : " ");
            a = b + 1;
        }
        from = to + 3;
    }
    if (!row.empty()) rows.push_back(row);
    return rows;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
namespace {
int SevenPxAChar(const std::string& s) { return 7 * (int)s.size(); }
bool Clear(const Rectangle& p, const Rectangle& c, float sw, float sh) {
    const bool apart = p.x + p.width <= c.x || c.x + c.width <= p.x || p.y + p.height <= c.y || c.y + c.height <= p.y;
    return apart && p.x >= 0 && p.y >= 0 && p.x + p.width <= sw && p.y + p.height <= sh;
}
}
TEST(ForgeHud, ThePanelStaysOnScreenAndOffTheMinimapColumn) {
    const float w = kForgeHudMinW, h = kForgeHudH;
    const Rectangle wide{ 1610, 112, 290, 340 }; // the minimap and its caption at 1920x1080
    const Rectangle a = ForgeHud_PanelRect(1920, 1080, w, h, wide, {});
    EXPECT_TRUE(Clear(a, wide, 1920, 1080));
    EXPECT_GE(a.y, wide.y + wide.height) << "below the caption, still at the right";
    const Rectangle small{ 650, 4, 290, 446 }; // at 960x540
    const Rectangle b = ForgeHud_PanelRect(960, 540, w, h, small, {});
    EXPECT_TRUE(Clear(b, small, 960, 540));
    EXPECT_LE(b.x + b.width, 480) << "off the crosshair";
    const Rectangle none = ForgeHud_PanelRect(1920, 1080, w, h, {}, {});
    EXPECT_EQ(none.x, 1920 - kForgeHudMargin - w);
    EXPECT_EQ(none.y, (1080 - h) / 2);
}
TEST(ForgeHud, ThePanelStaysOffTheAnvilsAimPanel) {
    const float w = kForgeHudMinW, h = kForgeHudH;
    for (const Vector2 s : { Vector2{ 1280, 720 }, Vector2{ 1366, 768 }, Vector2{ 1280, 800 }, Vector2{ 1920, 1080 } }) {
        const Rectangle aim{ s.x / 2 + 12, s.y / 2 + 34, 420, 112 }; // buildtool.cpp's machine readout on an anvil
        // a column narrow enough to leave room left of it, and none
        for (const Rectangle column : { Rectangle{ s.x - 210, 112, 190, 356 }, Rectangle{} }) {
            const Rectangle p = ForgeHud_PanelRect(s.x, s.y, w, h, column, aim);
            EXPECT_TRUE(Clear(p, aim, s.x, s.y)) << s.x << "x" << s.y;
            if (column.width > 0) { EXPECT_TRUE(Clear(p, column, s.x, s.y)) << s.x << "x" << s.y; }
        }
    }
    EXPECT_EQ(ForgeHud_PanelRect(1280, 720, w, h, {}, { 652, 394, 420, 112 }).x, kForgeHudEdge);
}
TEST(ForgeHud, TheStatusStackStandsClearOfAPanelAtTheLeftEdge) {
    const Rectangle panel = ForgeHud_PanelRect(960, 540, kForgeHudMinW, kForgeHudH, { 650, 4, 290, 446 }, {});
    ASSERT_EQ(panel.x, kForgeHudEdge);
    EXPECT_GE(ForgeHud_StackX(9, panel), panel.x + panel.width);
    EXPECT_EQ(ForgeHud_StackX(9, {}), 9);
}
TEST(ForgeHud, ThePanelHoldsItsWidestLine) {
    EXPECT_EQ(ForgeHud_PanelWidth(100), kForgeHudMinW);
    EXPECT_EQ(ForgeHud_PanelWidth(500), 500 + 2 * kForgeHudPad);
    const int maxW = kForgeHudMinW - 2 * kForgeHudPad;
    const std::string hint = "numpad 8 4 6 2 cursor   RMB stroke   PgUp/PgDn stroke type   End done   Insert quick forge";
    for (const std::string& text : { hint, std::string("QUICK FORGE: one strike makes it at 95% and more words (Insert: off)") }) {
        const auto rows = ForgeHud_Wrap(text, maxW, SevenPxAChar);
        ASSERT_FALSE(rows.empty());
        std::string joined;
        for (const std::string& r : rows) { EXPECT_LE(SevenPxAChar(r), maxW) << r; joined += r + " "; }
        EXPECT_NE(joined.find(text.substr(text.size() - 12)), std::string::npos) << "nothing is dropped";
    }
    EXPECT_EQ(ForgeHud_Wrap("waste 0", maxW, SevenPxAChar), std::vector<std::string>{ "waste 0" });
}
#endif
