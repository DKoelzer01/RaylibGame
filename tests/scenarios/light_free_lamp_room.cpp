// light/free-lamp-room (#3289 P9): free objects with a light reach give light through the light grid, as placed torches do.
// At night a closed 6 x 6 x 6 m shell of stone blocks (4 x 3 x 4 m inside) stands on a plot a few metres from the spawn,
// lifted 1 m so the ground does not poke in. A lantern (reach 8 m) is added with Plot::addFree on the floor and a candle
// (reach 4 m) on a block in the far corner. Checks: the grid gains exactly their two sources; the grid level next to the
// lantern beats the one next to the candle; the floor round the lantern and the block round the candle grow brighter on
// screen than in the same view without them; taking the lantern away takes its source out and darkens its floor again.
// Shots: free_lamp_room_dark (no objects), free_lamp_room_lit (both), free_lamp_room_candle (the lantern taken away).
#include "scenario.h"
#include "freecatalog.h"
#include "freegeom.h"
#include "lightlevel.h"
#include "player.h"
#include "plots.h"
#include "survival.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
Plot* plot = nullptr;
uint32_t lanternId = 0;
constexpr float kFloorY = 2.0f;                                  // m, plot y of the floor's top
const Vector3 kLantern = { 3.0f, kFloorY + 0.2f, 2.3f };         // box centre (box 0.25 x 0.4 x 0.25)
const Vector3 kCandle = { 4.5f, kFloorY + 1.0f + 0.1f, 4.5f };   // on the 1 m block in the far corner (box 0.1 x 0.2 x 0.1)
double lumLanternDark = 0.0, lumCandleDark = 0.0, lumLanternLit = 0.0, lumCandleLit = 0.0;
int sources0 = 0;

void View(ScenarioCtx& c) { c.camera(plot->toBody({ 1.15f, 4.7f, 1.15f }), plot->toBody({ 3.7f, 2.3f, 3.5f }), plot->up); }

FreeObj Obj(int kind, Vector3 centre, Int3 anchor) {
    FreeObj o;
    o.kind = (uint16_t)kind;
    o.pos[0] = (int32_t)lroundf(centre.x * 128.0f);
    o.pos[1] = (int32_t)lroundf(centre.y * 128.0f);
    o.pos[2] = (int32_t)lroundf(centre.z * 128.0f);
    const float q[4] = { 0.0f, 0.0f, 0.0f, 1.0f };
    FreeRot_Encode(q, o.rot);
    o.anchor = anchor;
    return o;
}

// Mean luminance (0..255) over the screen box of a horizontal square of half-size `half` m round plot point `p`.
double LumBox(ScenarioCtx& c, Vector3 p, float half) {
    float x0 = 1e9f, y0 = 1e9f, x1 = -1e9f, y1 = -1e9f;
    for (int k = 0; k < 4; ++k) {
        const Vector3 q = { p.x + ((k & 1) ? half : -half), p.y, p.z + ((k & 2) ? half : -half) };
        const Vector2 s = GetWorldToScreen(c.body->toWorld(plot->toBody(q)), c.world.camera);
        x0 = std::min(x0, s.x); y0 = std::min(y0, s.y); x1 = std::max(x1, s.x); y1 = std::max(y1, s.y);
    }
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* px = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = std::max(0, (int)y0); y < std::min(im.height, (int)y1); ++y)
        for (int x = std::max(0, (int)x0); x < std::min(im.width, (int)x1); ++x) { const Color k = px[y * im.width + x]; sum += 0.2126 * k.r + 0.7152 * k.g + 0.0722 * k.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
int Level(Vector3 plotPos) { return LightLevel_At(*player.nearest, plot->toBody(plotPos)).level; }
bool Relit() { return !LightLevel_Stats().busy; }
}

SCENARIO("light/free-lamp-room") {
    s.tags = { "visual", "light", "free-objects" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--sun-elev", "-30" }; // night: only the lantern and the candle light the room
    s.timeout = 150.0;
    s.needsRender = true;
    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("a closed room of stone blocks", 5.0, [](ScenarioCtx& c) {
        terrainTool.creative = false;
        survival.headlamp = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 8.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const int stone = std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0, want = 0;
        // 1 m blocks (2 x 2 x 2 cells) bx, bz 0..5, by 0..4 from 1 m up: floor (by 0), roof (by 4), walls round the edge.
        for (int by = 0; by <= 4; ++by)
            for (int bz = 0; bz <= 5; ++bz)
                for (int bx = 0; bx <= 5; ++bx) {
                    const bool shell = by == 0 || by == 4 || bx == 0 || bx == 5 || bz == 0 || bz == 5;
                    const bool candleBlock = by == 1 && bx == 4 && bz == 4;
                    if (!shell && !candleBlock) continue;
                    ++want;
                    if (plot->place(Part{ PartType::Block, { 2 * bx, 2 + 2 * by, 2 * bz }, 0, (uint8_t)stone }) >= 0) ++placed;
                }
        c.eq("every block of the room placed", placed, want);
        View(c);
        return true;
    });
    s.step("dark without the objects", 30.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingFor("an idle world and the grid relit");
        if (c.t < 1.5 || !WorldIdle() || !Relit()) return false;
        sources0 = LightLevel_Stats().sources;
        c.eq("no grid source in the empty room's plot", sources0, 0);
        lumLanternDark = LumBox(c, { kLantern.x, kFloorY, kLantern.z }, 0.6f);
        lumCandleDark = LumBox(c, { kCandle.x, kFloorY + 1.0f, kCandle.z }, 0.35f);
        c.metric("floor luminance round the lantern spot, dark", lumLanternDark, "/255", false);
        c.metric("block-top luminance round the candle spot, dark", lumCandleDark, "/255", false);
        c.shot("free_lamp_room_dark", 100.0);
        const int lantern = FreeCatalog_Find("lantern"), candle = FreeCatalog_Find("candle");
        if (!c.check("lantern and candle kinds exist", lantern >= 0 && candle >= 0)) return true;
        lanternId = plot->addFree(Obj(lantern, kLantern, { 4, 3, 4 }));
        plot->addFree(Obj(candle, kCandle, { 9, 5, 9 }));
        return true;
    });
    s.step("lit by the lantern and the candle", 15.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingFor("the grid relit with the two free sources");
        if (c.t < 1.0 || !Relit() || LightLevel_Stats().sources < sources0 + 2) return false;
        c.eq("the lantern and the candle are grid sources", LightLevel_Stats().sources, sources0 + 2);
        // (the grid keeps the brightest arrival: near the candle the lantern's light can win, so the candle's own levels
        // are read after the lantern is gone)
        const int atLantern = Level(kLantern), nearLantern = Level({ kLantern.x - 1.0f, kFloorY + 0.5f, kLantern.z });
        c.metric("grid level at the lantern", atLantern, "", false);
        c.metric("grid level 1 m from the lantern", nearLantern, "", false);
        c.eq("the lantern's cell holds its emission (8 m reach = level 64)", atLantern, 64);
        c.check("the floor by the lantern is lit", nearLantern >= 40, TextFormat("level %d", nearLantern));
        lumLanternLit = LumBox(c, { kLantern.x, kFloorY, kLantern.z }, 0.6f);
        lumCandleLit = LumBox(c, { kCandle.x, kFloorY + 1.0f, kCandle.z }, 0.35f);
        c.metric("floor luminance round the lantern, lit", lumLanternLit, "/255", false);
        c.metric("block-top luminance round the candle, lit", lumCandleLit, "/255", false);
        c.gt("the lantern brightens its floor on screen", lumLanternLit - lumLanternDark, 8.0);
        c.gt("the candle brightens its block on screen", lumCandleLit - lumCandleDark, 3.0);
        c.shot("free_lamp_room_lit", 100.0);
        c.check("the lantern removed", plot->removeFree(lanternId));
        return true;
    });
    s.step("the lantern taken away", 15.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingFor("the grid relit with the candle only");
        if (c.t < 1.0 || !Relit() || LightLevel_Stats().sources > sources0 + 1) return false;
        c.eq("only the candle is left a source", LightLevel_Stats().sources, sources0 + 1);
        const double lum = LumBox(c, { kLantern.x, kFloorY, kLantern.z }, 0.6f);
        c.metric("floor luminance round the lantern spot, lantern gone", lum, "/255", false);
        c.check("its floor darkens again", lum < lumLanternLit - 4.0, TextFormat("%.1f vs lit %.1f", lum, lumLanternLit));
        const int atCandle = Level(kCandle), nearCandle = Level({ kCandle.x - 1.0f, kCandle.y, kCandle.z });
        c.metric("grid level at the candle", atCandle, "", false);
        c.metric("grid level 1 m from the candle", nearCandle, "", false);
        c.eq("the candle's cell holds its emission (4 m reach = level 32, half the lantern's)", atCandle, 32);
        // (the grid's 1 m cells follow the body's axes, not the plot's: 1 m along the plot can be two cell steps, 16 levels)
        c.check("the candle lights its corner", nearCandle >= 12, TextFormat("level %d", nearCandle));
        const int wasLantern = Level(kLantern);
        c.check("the lantern's cell keeps only the candle's dimmer light", wasLantern < 32, TextFormat("level %d", wasLantern));
        c.shot("free_lamp_room_candle", 100.0);
        return true;
    });
    s.step("done", 1.0, [](ScenarioCtx& c) {
        View(c);
        c.keepCapture("a lantern and a candle lighting a closed block room at night (#3289 P9): for a person to judge");
        return true;
    });
}
