#include "forgeplay.h"
#include "buildtool.h"
#include "composed.h"
#include "factory.h"
#include "forgehud.h"
#include "gameui.h"
#include "machineact.h"
#include "machinemodels.h"
#include "net.h"
#include "playersession.h"
#include "plots.h"
#include "world.h"
#include "skills.h"
#include "terraintool.h"
#include "navigation.h"
#include <raylib.h>
#include <algorithm>
#include <cstdlib>
#include <tuple>
#include <string>

void ForgePlay_Step(ForgePlayState& s, int dx, int dy) {
    s.cx = std::clamp(s.cx + dx, 0, kForgeW - 1);
    s.cy = std::clamp(s.cy + dy, 0, kForgeH - 1);
    if (dx != 0 || dy != 0) { s.dx = dx; s.dy = dy; }
}
void ForgePlay_Aim(ForgePlayState& s, int x, int y) {
    if (x == s.ax && y == s.ay) return;
    s.ax = x; s.ay = y;
    if (x < 0 || y < 0 || (x == s.cx && y == s.cy)) return;
    const int dx = x - s.cx, dy = y - s.cy;
    if (std::abs(dx) >= std::abs(dy)) { s.dx = dx > 0 ? 1 : -1; s.dy = 0; }
    else { s.dx = 0; s.dy = dy > 0 ? 1 : -1; }
    s.cx = x; s.cy = y;
}
void ForgePlay_AimRay(ForgePlayState& s, const ForgeAimRay& ray, int x, int y) {
    constexpr float kMoveM = 0.01f, kTurn = 0.002f; // GUESS: what a resting player's ray may wander (metres, radians)
    const Vector3 d = { ray.dir.x - s.ray.dir.x, ray.dir.y - s.ray.dir.y, ray.dir.z - s.ray.dir.z };
    const double ox = ray.origin.x - s.ray.origin.x, oy = ray.origin.y - s.ray.origin.y, oz = ray.origin.z - s.ray.origin.z;
    if (d.x * d.x + d.y * d.y + d.z * d.z < kTurn * kTurn && ox * ox + oy * oy + oz * oz < kMoveM * kMoveM) return;
    s.ray = ray; // only when it moved, so a slow sweep adds up
    ForgePlay_Aim(s, x, y);
}
void ForgePlay_CycleStroke(ForgePlayState& s, int by) {
    constexpr int n = kForgeStrokeKinds;
    s.stroke = (ForgeStroke)((((int)s.stroke + by) % n + n) % n);
}
ForgeMove ForgePlay_MakeMove(const ForgePlayState& s) {
    ForgeMove m{};
    m.type = s.stroke; m.x = (int8_t)s.cx; m.y = (int8_t)s.cy;
    if (s.stroke == ForgeStroke::Draw) { m.dx = (int8_t)s.dx; m.dy = (int8_t)s.dy; }
    return m;
}
const char* ForgePlay_StrokeName(ForgeStroke t) {
    switch (t) { case ForgeStroke::Flatten: return "Flatten"; case ForgeStroke::Draw: return "Draw"; case ForgeStroke::Upset: return "Upset";
                 case ForgeStroke::Punch: return "Punch"; case ForgeStroke::Reheat: return "Reheat"; }
    return "?";
}
int ForgePlay_SkillCap(const SkillState& s) { return Skills_SmithingCapOf(s); }

namespace {
ForgePlayState state;
std::tuple<uint64_t, uint32_t, int> stateFor{ 0, 0, -1 };
Rectangle leftPanel{}; // the panel as drawn this frame, when it is at the left edge
struct ForgeSeen { std::tuple<uint64_t, uint32_t, int> key{}; int strokes = 0; double at = -1e9; };
// (#5123) Is there a new stroke to show: the same anvil, watched without a break, its count up. After a gap (looked away, a
// loading screen) it is a first look. frameS: the last frame's time, so a slow frame is no gap.
bool SawStroke(ForgeSeen& s, const std::tuple<uint64_t, uint32_t, int>& key, int strokes, double now, double frameS) {
    const bool struck = key == s.key && strokes > s.strokes && now - s.at < std::max(0.5, 3.0 * frameS); // GUESS
    s = { key, strokes, now };
    return struck;
}
}

const ForgePlayState& ForgePlay_State() { return state; }

bool ForgePlay_Update(uint64_t body, uint32_t plot, int part, bool hammerHeld, bool rmbPressed, bool rmbDown, const ForgeAimRay* aim) {
    const SkillState& mine = LocalSession().skills;
    Factory::SetSmithingSkillCap(ForgePlay_SkillCap(mine));
    Factory::SetSmithingPerks(Skills_ForgePercent(mine, "forge_repair"), Skills_ForgePercent(mine, "forge_save")); // (#3361)
    Factory::ForgeSessionView v;
    if (!Factory::ForgeSession(body, plot, part, v)) return false;
    const auto key = std::make_tuple(body, plot, part);
    if (key != stateFor) { state = ForgePlayState{}; stateFor = key; }
    if (IsKeyPressed(KEY_INSERT)) {
        if (gForgeRequest && Factory::Remote()) gForgeRequest(body, plot, part, v.quick ? 4 : 3, 0, 0, 0, 0, 0); // (#1613 slice 4) joined: the host switches it (the HUD follows its state)
        else Factory::SetQuickForge(body, plot, part, !v.quick);
        GameUI_Toast(v.quick ? "Quick forge off: strike it yourself" : TextFormat("Quick forge on: one strike makes it at %d%%", Forge_QuickQuality()));
        return false;
    }
    {   // (#5123) a stroke that moved metal since the last look (ours, a tick or a round trip after the click): sparks at the cursor
        static ForgeSeen seen;
        const bool struck = SawStroke(seen, key, v.state.strokes, GetTime(), GetFrameTime());
        Planetoid* b = Planetoid::find(body);
        const Plot* p = b && b->plots ? b->plots->byId(plot) : nullptr;
        if (p && struck) Machines_ForgeStrike(*b, *p, part, v.state.h, state.cx, state.cy);
    }
    if (v.quick) return false; // the old hold-RMB strike does it
    if (!hammerHeld) return false;
    if (aim) { // (#5123) the crosshair picks the cell
        int x = -1, y = -1;
        Planetoid* b = Planetoid::find(body);
        const Plot* p = b && b->plots ? b->plots->byId(plot) : nullptr;
        if (p) Machines_ForgeAim(*p, part, v.state.h, aim->origin, aim->dir, x, y);
        ForgePlay_AimRay(state, *aim, x, y);
    }
    if (IsKeyPressed(KEY_KP_8)) ForgePlay_Step(state, 0, -1);
    if (IsKeyPressed(KEY_KP_2)) ForgePlay_Step(state, 0, 1);
    if (IsKeyPressed(KEY_KP_4)) ForgePlay_Step(state, -1, 0);
    if (IsKeyPressed(KEY_KP_6)) ForgePlay_Step(state, 1, 0);
    if (IsKeyPressed(KEY_PAGE_UP)) ForgePlay_CycleStroke(state, -1);
    if (IsKeyPressed(KEY_PAGE_DOWN)) ForgePlay_CycleStroke(state, 1);
    if (v.pattern) Machines_SetForgeCursor(body, plot, part, state.cx, state.cy, v.pattern->h); // (#5123) its marks on the workpiece
    if (IsKeyPressed(KEY_END)) {
        if (gForgeRequest && Factory::Remote()) { if (!v.finished) { gForgeRequest(body, plot, part, 2, 0, 0, 0, 0, 0); GameUI_Toast("The piece is done"); } } // (#1613 slice 4) joined: the host scores it
        else if (Factory::ForgeFinish(body, plot, part)) GameUI_Toast("The piece is done");
    }
    if (rmbPressed) {
        bool played = false;
        const AnvilStrike r = BuildTool_StrokeAnvil(body, plot, part, ForgePlay_MakeMove(state), &played);
        if (r == AnvilStrike::NoHammer) GameUI_Toast("Hammering needs a smith's hammer in hand (craft one: Tab)");
        else if (r == AnvilStrike::TooWeak) GameUI_Toast("This metal needs a better hammer");
        else if (played && gSkillEvent && !Factory::Remote()) gSkillEvent("forge_stroke", 1.0, Vector3{}); // Smithing XP, per stroke
    }
    return rmbDown || rmbPressed; // the click is the stroke's, not the old hold-RMB strike's (#1716)
}

Rectangle ForgePlay_LeftPanel() { return leftPanel; }
bool ForgePlay_TookTopLeft() { const bool took = leftPanel.width > 0; leftPanel = {}; return took; }

void ForgePlay_Draw(uint64_t body, uint32_t plot, int part, Rectangle aimPanel) {
    Factory::ForgeSessionView v;
    if (!Factory::ForgeSession(body, plot, part, v) || !v.pattern) return;
    constexpr int cell = kHudCell;
    const int w = kForgeW * cell, h = kForgeH * cell;
    const int cap = std::min(v.anvilCap, Factory::SmithingSkillCap());
    const int q = Forge_Quality(v.state, *v.pattern, v.anvilCap, Factory::SmithingSkillCap());
    const std::string title = std::string("Forging: ") + v.pattern->id;
    const std::string quality = TextFormat("now %d%% %s (cap %d%%)", q, Forge_Grade(q), cap);
    const int panelW = ForgeHud_PanelWidth(std::max(MeasureText(title.c_str(), 16), MeasureText(quality.c_str(), 16)));
    Rectangle column{}; // the minimap and its caption
    if (Nav_MinimapShown()) column = ForgeHud_Union(Nav_MinimapRect(), GameUI_MapCaptionRect());
    const Rectangle panel = ForgeHud_PanelRect((float)GetScreenWidth(), (float)GetScreenHeight(), (float)panelW, (float)kForgeHudH, column, aimPanel);
    leftPanel = panel.x <= kForgeHudEdge ? panel : Rectangle{};
    const int x0 = (int)panel.x + kForgeHudPad, y0 = (int)panel.y + kForgeHudTop;
    DrawRectangleRec(panel, Fade(BLACK, 0.6f));
    DrawText(title.c_str(), x0, y0 - 58, 16, SKYBLUE);
    DrawText(quality.c_str(), x0, y0 - 40, 16, SKYBLUE);
    const float heat = v.state.heat / (float)kForgeHeatFull;
    DrawRectangle(x0, y0 - 18, w, 8, Fade(RAYWHITE, 0.2f));
    DrawRectangle(x0, y0 - 18, (int)(w * heat), 8, v.state.heat < kForgeWorkingHeat ? Color{ 120, 130, 160, 255 } : Color{ 255, (unsigned char)(120 + 100 * heat), 40, 255 });
    DrawRectangle(x0 + w * kForgeWorkingHeat / kForgeHeatFull - 1, y0 - 20, 2, 12, RAYWHITE); // under it nothing moves: Reheat
    for (int y = 0; y < kForgeH; ++y) for (int x = 0; x < kForgeW; ++x) {
        const int i = y * kForgeW + x, cur = v.state.h[i], want = v.pattern->h[i];
        const int px = x0 + x * cell, py = y0 + y * cell;
        DrawRectangle(px, py, cell - 1, cell - 1, Color{ (unsigned char)(40 + 60 * cur), (unsigned char)(30 + 35 * cur), (unsigned char)(25 + 20 * cur), 255 });
        if (want > 0 || cur > 0) DrawText(TextFormat("%d", cur), px + 8, py + 4, 18, cur == want ? Color{ 150, 240, 150, 255 } : cur > want ? Color{ 255, 150, 110, 255 } : RAYWHITE);
        if (want > 0) DrawRectangleLines(px + 1, py + 1, cell - 3, cell - 3, cur == want ? Color{ 90, 200, 90, 255 } : Color{ 200, 200, 120, 160 });
        if (x == state.cx && y == state.cy) DrawRectangleLinesEx(Rectangle{ (float)px, (float)py, (float)cell - 1, (float)cell - 1 }, 2.0f, YELLOW);
    }
    const char* dir = state.dx > 0 ? "east" : state.dx < 0 ? "west" : state.dy > 0 ? "south" : "north";
    // The two text lines under the grid, each wrapped to the panel, one under the other. (The lambda shadows raylib's
    // DrawText on purpose, so the calls below read as before: #5358 edits one of them. Their y is not used.)
    int textY = y0 + h + 8;
    const auto DrawText = [&](const char* text, int x, int, int size, Color colour) {
        for (const std::string& r : ForgeHud_Wrap(text, panelW - 2 * kForgeHudPad, [size](const std::string& t) { return MeasureText(t.c_str(), size); })) {
            ::DrawText(r.c_str(), x, textY, size, colour);
            textY += size + 4;
        }
    };
    DrawText(v.quick ? TextFormat("QUICK FORGE: one strike makes it at %d%% (Insert: off)", Forge_QuickQuality())
                     : TextFormat("stroke: %s%s%s   strokes %d   waste %d", ForgePlay_StrokeName(state.stroke), state.stroke == ForgeStroke::Draw ? " to the " : "", state.stroke == ForgeStroke::Draw ? dir : "", v.state.strokes, v.state.waste),
             x0, y0 + h + 8, 16, RAYWHITE);
    DrawText("aim / numpad 8462 cursor   RMB stroke   PgUp/PgDn stroke type   End done   Insert quick forge", x0, y0 + h + 32, 12, Fade(RAYWHITE, 0.7f));
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
TEST(ForgePlay, TheCursorStaysOnTheGridAndAimsADraw) {
    ForgePlayState s;
    for (int i = 0; i < 20; ++i) ForgePlay_Step(s, 1, 0);
    EXPECT_EQ(s.cx, kForgeW - 1);
    ForgePlay_Step(s, 0, -1);
    EXPECT_EQ(s.dy, -1);
    EXPECT_EQ(s.dx, 0) << "a Draw goes the way the cursor last moved";
    for (int i = 0; i < 20; ++i) ForgePlay_Step(s, -1, 0);
    EXPECT_EQ(s.cx, 0);
    ForgeMove m = ForgePlay_MakeMove(s);
    EXPECT_EQ(m.type, ForgeStroke::Draw);
    EXPECT_EQ(m.x, 0);
    EXPECT_EQ(m.dx, -1);
    s.stroke = ForgeStroke::Punch;
    m = ForgePlay_MakeMove(s);
    EXPECT_EQ(m.dx, 0) << "only a Draw has a direction";
}
TEST(ForgePlay, TheAimMovesTheCursorOnlyWhenItsCellChanges) { // (#5123)
    ForgePlayState s;
    ForgePlay_Aim(s, 2, 4);
    EXPECT_EQ(s.cx, 2);
    EXPECT_EQ(s.cy, 4);
    EXPECT_EQ(s.dx, -1) << "a Draw goes the way the cursor moved";
    ForgePlay_Step(s, 0, 1);
    ForgePlay_Aim(s, 2, 4);
    EXPECT_EQ(s.cy, 5) << "the numpad holds while the aim rests";
    ForgePlay_Aim(s, -1, -1);
    EXPECT_EQ(s.cx, 2) << "a miss leaves the cursor";
    ForgePlay_Aim(s, 2, 4);
    EXPECT_EQ(s.cy, 4) << "back on the cell: it follows again";
    EXPECT_EQ(s.dx, 0);
    EXPECT_EQ(s.dy, -1);
}
TEST(ForgePlay, ARestingRayKeepsTheNumpadCursorWhenItsCellChanges) { // (#5123)
    ForgePlayState s;
    ForgeAimRay ray{ DVec3(Vector3{ 0, 1, 0 }), { 0, -1, 0 } };
    ForgePlay_AimRay(s, ray, 2, 4);
    EXPECT_EQ(s.cx, 2);
    ForgePlay_Step(s, 1, 0);
    ray.dir.x = 0.001f;
    ForgePlay_AimRay(s, ray, 2, 3); // the column was struck down: the same ray now picks the one behind
    EXPECT_EQ(s.cx, 3);
    EXPECT_EQ(s.cy, 4);
    ray.dir.x = 0.01f;
    ForgePlay_AimRay(s, ray, 2, 3);
    EXPECT_EQ(s.cx, 2) << "the crosshair moved: it picks again";
    EXPECT_EQ(s.cy, 3);
}
TEST(ForgePlay, AStrokeShowsOnlyWhileTheAnvilIsWatched) { // (#5123)
    ForgeSeen s;
    const auto anvil = std::make_tuple(uint64_t{ 1 }, uint32_t{ 2 }, 3);
    EXPECT_FALSE(SawStroke(s, anvil, 4, 10.0, 0.016)) << "a first look";
    EXPECT_TRUE(SawStroke(s, anvil, 5, 10.1, 0.016));
    EXPECT_FALSE(SawStroke(s, anvil, 5, 10.2, 0.016)) << "no new stroke";
    EXPECT_FALSE(SawStroke(s, anvil, 9, 30.0, 0.016)) << "looked away and back";
    EXPECT_TRUE(SawStroke(s, anvil, 10, 31.0, 0.6)) << "a slow frame is no gap";
}
TEST(ForgePlay, StrokesCycleBothWays) {
    ForgePlayState s;
    ForgePlay_CycleStroke(s, 1);
    EXPECT_EQ(s.stroke, ForgeStroke::Upset);
    ForgePlay_CycleStroke(s, 3);
    EXPECT_EQ(s.stroke, ForgeStroke::Flatten);
    ForgePlay_CycleStroke(s, -1);
    EXPECT_EQ(s.stroke, ForgeStroke::Reheat);
}
TEST(ForgePlay, TheSmithingLevelSetsTheCap) {
    SkillState s;
    EXPECT_EQ(ForgePlay_SkillCap(s), 105);
    for (int n = 1; n <= 25; ++n) s.xp["smithing"] += Skills_XpForLevel(n);
    EXPECT_EQ(ForgePlay_SkillCap(s), 130);
    EXPECT_EQ(Forge_AnvilCap(1), 118) << "the bronze anvil";
}
#endif
