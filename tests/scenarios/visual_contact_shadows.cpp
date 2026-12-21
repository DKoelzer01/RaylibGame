// visual/contact-shadows (#137): the dark line where an object sits on the ground. A 1 m stone block (2 x 2 x 2 cubes) on
// the sandbox ground by day, seen from two opposite sides, 3 m away and 1.4 m up. Each view measures the ground's
// luminance in a small box just in front of the block's base (0.1 m out) and in one on open ground (0.8 m out); the
// darkening is 1 - base / open. One side's base lies in the block's cast shadow (the shadow map's work); the check is on
// the other, sunlit one, where only the contact shadow (a march toward the sun) and the SSAO pass's grounding term darken
// it. RAYLIBGAME_CONTACT_SHADOWS=0 RAYLIBGAME_SSAO=0 turns both off: the failing case.
#include "scenario.h"
#include "plots.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
Plot* plot = nullptr;
double sunlit = 1.0; // the lower darkening of the two sides: the side whose base is out of the block's cast shadow

// Mean luminance (0..255) of a (2r+1)-pixel box of the screen around a point.
double BoxLum(Vector2 at, int r) {
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* px = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = (int)at.y - r; y <= (int)at.y + r; ++y)
        for (int x = (int)at.x - r; x <= (int)at.x + r; ++x) {
            if (x < 0 || y < 0 || x >= im.width || y >= im.height) continue;
            const Color c = px[y * im.width + x]; sum += 0.2126 * c.r + 0.7152 * c.g + 0.0722 * c.b; ++n;
        }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
// The view from side s (+1: the block's +z face, -1: its -z face). Plot space is metres; the block spans 0..1 in x, y, z.
void Look(ScenarioCtx& c, float s) {
    const float zFace = s > 0 ? 1.0f : 0.0f;
    // Aimed at the block's face, so the crosshair's aim ring sits on the block, not on the ground measured.
    c.camera(plot->toBody({ 0.5f, 1.4f, zFace + s * 3.0f }), plot->toBody({ 0.5f, 0.7f, zFace }), plot->up);
}
Vector2 Screen(ScenarioCtx& c, Vector3 plotPos) { return GetWorldToScreen(c.body->toWorld(plot->toBody(plotPos)), c.world.camera); }
void Measure(ScenarioCtx& c, float s, const char* name) {
    const float zFace = s > 0 ? 1.0f : 0.0f;
    double base = 0.0, open = 0.0; // three points along the base, each against open ground straight out from it
    for (float x : { 0.2f, 0.5f, 0.8f }) {
        base += BoxLum(Screen(c, { x, 0.0f, zFace + s * 0.1f }), 3) / 3.0;
        open += BoxLum(Screen(c, { x, 0.0f, zFace + s * 0.8f }), 3) / 3.0;
    }
    const double dark = open > 1.0 ? 1.0 - base / open : 0.0;
    c.metric(TextFormat("%s: base luminance", name), base, "/255", false);
    c.metric(TextFormat("%s: open ground luminance", name), open, "/255", false);
    c.metric(TextFormat("%s: darkening at the base", name), dark, "", false);
    sunlit = std::min(sunlit, dark);
    c.shot(name, 100.0); // a picture to judge by eye: the look is meant to change (#137)
}
}

SCENARIO("visual/contact-shadows") {
    s.tags = { "visual", "shadows", "gpu-only" }; // (#4964) SSAO + contact-shadow march: fill-heavy, meaningless on llvmpipe
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a 1 m stone block on the ground", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.02f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const int stone = BuildMaterialForItem("stone");
        int placed = 0;
        for (int x = 0; x < 2; ++x)
            for (int y = 0; y < 2; ++y)
                for (int z = 0; z < 2; ++z) placed += plot->place(Part{ PartType::Cube, { x, y, z }, 0, (uint8_t)std::max(0, stone) }) >= 0 ? 1 : 0;
        c.eq("eight cubes placed", placed, 8);
        Look(c, 1.0f);
        return true;
    });
    s.step("view from +z", 10.0, [](ScenarioCtx& c) { Look(c, 1.0f); if (c.t < 1.5) return false; Measure(c, 1.0f, "side_a"); return true; });
    s.step("view from -z", 10.0, [](ScenarioCtx& c) { Look(c, -1.0f); if (c.t < 1.5) return false; Measure(c, -1.0f, "side_b"); return true; });
    s.step("a dark line at the base", 5.0, [](ScenarioCtx& c) {
        // Without contact shadows and grounding the sunlit base is ~8% lighter than open ground; with them ~11% darker.
        c.gt("the sunlit side's base darker than open ground", sunlit, 0.05);
        return true;
    });
}
