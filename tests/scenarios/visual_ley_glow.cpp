// visual/ley-glow (#2772): magic sight's ley lines light the ground they run through. Seed 42 starts at night (the glow's
// strong case). The player stands 4 m beside the nearest strong ley line of the start and looks at it: with sight off the
// ground there is dark; with sight on the ribbon brightens it, and its ground glow (Magic_LeyGroundGlow, 3x the ribbon's
// width, turned off and on with Magic_SetLeyGroundGlowScale) brightens it more.
#include "scenario.h"
#include "magic.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
Vector3 lineAt{}; // body-local, on the ground on the line
double lumOff = 0.0, lumRibbon = 0.0, lumRibbonOff = 0.0;
// The ribbon over the line: magic sight draws it 0.8 m over the height field (about 100 px above the ground there from 4 m).
Vector3 RibbonAt() { return Vector3Add(lineAt, Vector3Scale(Vector3Normalize(lineAt), 0.8f)); }

Vector3 Ground(ScenarioCtx& c, Vector3 dir) { dir = Vector3Normalize(dir); return Vector3Scale(dir, c.field->radius + c.field->elevation(dir)); }
// Look at body-local `at` from the camera (at eye height: from the player's feet the point sat at the screen's bottom edge).
void LookAt(ScenarioCtx& c, Vector3 at) {
    player.forward = Vector3Normalize(Vector3Subtract(c.body->toWorld(at), c.world.camera.position));
}
// Body-local `at` in front of the camera and inside the screen with a margin (else a box round it measures nothing).
bool OnScreen(ScenarioCtx& c, Vector3 at) {
    const Vector3 w = c.body->toWorld(at);
    const Vector3 fwd = Vector3Subtract(c.world.camera.target, c.world.camera.position);
    if (Vector3DotProduct(Vector3Subtract(w, c.world.camera.position), fwd) <= 0.0f) return false;
    const Vector2 s = GetWorldToScreen(w, c.world.camera);
    return s.x > 80 && s.y > 80 && s.x < GetScreenWidth() - 80 && s.y < GetScreenHeight() - 80;
}
// Mean luminance (0..255) of the screen box round body-local `at`, `half` px each way.
double LumAround(ScenarioCtx& c, Vector3 at, int half) {
    const Vector2 s = GetWorldToScreen(c.body->toWorld(at), c.world.camera);
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* p = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = std::max(0, (int)s.y - half); y < std::min(im.height, (int)s.y + half); ++y)
        for (int x = std::max(0, (int)s.x - half); x < std::min(im.width, (int)s.x + half); ++x) { const Color k = p[y * im.width + x]; sum += 0.2126 * k.r + 0.7152 * k.g + 0.0722 * k.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
}

SCENARIO("visual/ley-glow") {
    s.tags = { "visual", "magic", "planet" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;
    s.step("stand beside a ley line", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world and the mana field");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const ManaField* f = Magic_Field(c.world);
        if (!f) return false;
        const Vector3 start = Vector3Normalize(c.body->toLocal(c.spawnDirWorld()));
        std::vector<ManaSegment> segs;
        f->lineSegments(start, 600.0f, 4.0f, 0.3f, segs);
        const ManaSegment* best = nullptr; float bestD = 1e30f;
        for (const ManaSegment& sg : segs) {
            const float d = Vector3Distance(Vector3Normalize(Vector3Add(sg.a, sg.b)), start);
            if (d < bestD) { bestD = d; best = &sg; }
        }
        c.check("a strong ley line within 600 m", best != nullptr);
        if (!best) return true;
        const Vector3 mid = Vector3Normalize(Vector3Add(best->a, best->b));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(best->b, best->a), mid));
        lineAt = Ground(c, mid);
        const Vector3 stand = Vector3Add(Vector3Scale(mid, c.field->radius), Vector3Scale(side, 4.0f));
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.body->dirToWorld(Vector3Normalize(stand)));
        MagicPlayerState& m = LocalSession().magic;
        MagicSight_SetShown(m, false);
        return true;
    });
    s.step("sight off", 20.0, [](ScenarioCtx& c) {
        LookAt(c, lineAt);
        c.waitingFor("the world idle and the line on screen");
        if (c.t < 1.0 || !WorldIdle() || !OnScreen(c, lineAt)) return false;
        lumOff = LumAround(c, lineAt, 60);
        lumRibbonOff = LumAround(c, RibbonAt(), 40);
        c.metric("luminance on the line, sight off", lumOff, "/255", false);
        return true;
    });
    s.step("sight on, no ground glow", 5.0, [](ScenarioCtx& c) {
        LookAt(c, lineAt);
        MagicPlayerState& m = LocalSession().magic;
        if (!m.sight) MagicSight_Learn(m);
        m.pool = m.poolMax;
        MagicSight_SetShown(m, true);
        Magic_SetLeyGroundGlowScale(0.0f);
        if (c.t < 0.6) return false;
        lumRibbon = LumAround(c, lineAt, 60);
        const double onRibbon = LumAround(c, RibbonAt(), 40);
        c.metric("luminance on the line, ribbon only", lumRibbon, "/255", false);
        c.metric("luminance on the ribbon", onRibbon, "/255", false);
        c.gt("sight shows the ribbon", onRibbon - lumRibbonOff, 3.0);
        return true;
    });
    s.step("and its ground glow", 5.0, [](ScenarioCtx& c) {
        LookAt(c, lineAt);
        Magic_SetLeyGroundGlowScale(1.0f);
        if (c.t < 0.6) return false;
        const double lumGlow = LumAround(c, lineAt, 60);
        c.metric("luminance on the line, with the ground glow", lumGlow, "/255", false);
        c.metric("ground glow bands drawn", Magic_LeyGlowDrawn(), "", false);
        c.gt("the line's ground glow is drawn", Magic_LeyGlowDrawn(), 0.5);
        c.gt("the ground glow lights the ground round the line", lumGlow - lumRibbon, 1.0);
        return true;
    });
}
