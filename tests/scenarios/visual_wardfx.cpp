// visual/ward-dome (#2776): ward domes and rune marks (src/space/wardfx.h), by day. The player stands at the start looking
// ahead and a little down. A 3 m dome on the ground 7 m ahead brightens the screen where it stands; a hit on its near side
// sends a ripple over it (brighter still while it runs, gone after kWardRippleS). Then, looking down, a rune mark on the
// ground 1.8 m ahead brightens it, and flashes brighter when triggered.
#include "scenario.h"
#include "foliage.h"
#include "player.h"
#include "wardfx.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
Vector3 domeAt{}, runeAt{};
double lumBare = 0.0, lumDome = 0.0, lumDomeWide = 0.0, lumHit = 0.0, lumRuneBare = 0.0, lumRune = 0.0, lumFlash = 0.0;

void LookAhead(float down = 0.25f) {
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(player.forward, Vector3Scale(player.up, Vector3DotProduct(player.forward, player.up))));
    player.forward = Vector3Normalize(Vector3Subtract(ahead, Vector3Scale(player.up, down)));
}
// The rune: looking down at it close by, where the ground shows between the grass blades (as visual/spellfx-table's scorch).
// The crosshair a little beyond the rune (the held tool's preview sits at the crosshair), and no foliage: knee-high grass
// covers the ground 1.8 m ahead, and a mark lying flat on it shows only where the blades part (a rune belongs on a floor:
// a shrine's, a plot's). The steps put foliage back when they are done.
void LookAtRune() { LookAhead(0.55f); foliageEnabled = false; }
// px each way round the rune's centre: the whole 1 m glyph at 1.8 m (about 140 px across at 960 wide). The class glyph is a
// ring, empty in the middle: a box on the centre alone saw nothing (capture ward-rune2776-044740).
constexpr int kRuneBox = 70;
// On the ground `dist` m ahead of the player, body-local.
Vector3 GroundAhead(ScenarioCtx& c, float dist) {
    const Vector3 eye = (player.position - c.world.renderOrigin).toFloat();
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(player.forward, Vector3Scale(player.up, Vector3DotProduct(player.forward, player.up))));
    const Vector3 d = Vector3Normalize(c.body->toLocal(Vector3Add(eye, Vector3Scale(ahead, dist))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d));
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
// The drawn terrain under body-local `local` (a ray down from 2 m above it): the field's elevation can sit tens of cm under
// the meshed surface, and a rune lifted 3 cm off it is hidden by the depth test (as visual/spellfx-table's TerrainBelow).
Vector3 TerrainBelow(ScenarioCtx& c, Vector3 local) {
    const Vector3 up = Vector3Normalize(local);
    const Ray ray{ c.body->toWorld(Vector3Add(local, Vector3Scale(up, 2.0f))), Vector3Negate(c.body->dirToWorld(up)) };
    TerrainHit hit;
    return RaycastTerrain(c.world, ray, 6.0f, hit) && hit.planetoid == c.body ? hit.local : local;
}
// Where the 3 m dome's light is. Its fresnel shell is nearly clear face-on and bright at the silhouette: the top, seen from
// the side (a box on its middle saw +1 against the bare ground, 2026-12-01). The ripple's ring runs over the whole dome: a
// box over all of it (about 300 px across at 7 m).
Vector3 DomeTop() { return Vector3Add(domeAt, Vector3Scale(Vector3Normalize(domeAt), 2.85f)); }
Vector3 DomeMiddle() { return Vector3Add(domeAt, Vector3Scale(Vector3Normalize(domeAt), 1.5f)); }
constexpr int kDomeBox = 150;
// Body-anchored: the steps run before the world's update, so a render-space matrix built here is a frame stale by the
// draw (the rune landed 2 m off at orbital speed: 2026-12-01).
void SubmitDome(ScenarioCtx& c) { WardFx_Dome(1, WardFxAt(*c.body, DVec3(domeAt)), Vector3Normalize(domeAt), 3.0f, 0x9AD8FF); }
void SubmitRune(ScenarioCtx& c) { WardFx_Rune(2, WardFxAt(*c.body, DVec3(runeAt)), Vector3Normalize(runeAt), "class:E", 1.0f, 0xC8A0FF); }
}

SCENARIO("visual/ward-dome") {
    s.tags = { "visual", "magic", "planet" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } }; // the rune glyphs are the spell icon atlas, made only with magic on
    s.timeout = 90.0;
    s.step("stand at the start", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        WardFx_Clear();
        return true;
    });
    s.step("look ahead, no ward", 10.0, [](ScenarioCtx& c) {
        LookAhead();
        c.waitingFor("the world idle and the ground ahead on screen");
        if (c.t < 0.6 || !WorldIdle()) return false;
        domeAt = GroundAhead(c, 7.0f);
        lumBare = LumAround(c, DomeTop(), 30);
        if (lumBare < 30.0) return false; // (a loading screen or a frame still fading in: the daylit ground is ~90)
        c.metric("luminance without the dome", lumBare, "/255", false);
        return true;
    });
    s.step("a dome", 5.0, [](ScenarioCtx& c) {
        LookAhead();
        SubmitDome(c);
        if (c.t < 0.5) return false;
        lumDome = LumAround(c, DomeTop(), 30);
        lumDomeWide = LumAround(c, DomeMiddle(), kDomeBox);
        c.metric("luminance with the dome", lumDome, "/255", false);
        c.gt("the dome is drawn", WardFx_DomesDrawn(), 0.5);
        c.gt("the dome brightens what is behind it", lumDome - lumBare, 2.0);
        return true;
    });
    s.step("a hit ripples", 5.0, [](ScenarioCtx& c) {
        LookAhead();
        SubmitDome(c);
        static bool hit = false;
        if (!hit) {
            // On its near side, half way up: the direction from the dome's centre to the player, in body axes.
            const Vector3 up = Vector3Normalize(domeAt);
            const Vector3 toMe = Vector3Subtract(c.body->toLocal((player.position - c.world.renderOrigin).toFloat()), domeAt);
            const Vector3 flat = Vector3Normalize(Vector3Subtract(toMe, Vector3Scale(up, Vector3DotProduct(toMe, up))));
            WardFx_Hit(1, Vector3Add(flat, Vector3Scale(up, 0.6f)));
            hit = true;
            c.eq("one ripple", WardFx_HitCount(1), 1);
        }
        if (c.t < 0.25) return false; // the ring a little way out from the hit
        lumHit = LumAround(c, DomeMiddle(), kDomeBox);
        c.metric("luminance over the dome", lumDomeWide, "/255", false);
        c.metric("luminance over the dome, a ripple", lumHit, "/255", false);
        c.gt("the ripple brightens the dome", lumHit - lumDomeWide, 1.0);
        return true;
    });
    s.step("the ripple runs out", 5.0, [](ScenarioCtx& c) {
        LookAhead();
        SubmitDome(c);
        if (c.t < kWardRippleS) return false;
        c.eq("no ripples left", WardFx_HitCount(1), 0);
        return true;
    });
    s.step("look down, no rune", 5.0, [](ScenarioCtx& c) {
        LookAtRune();
        if (c.t < 0.6) return false; // (the camera has turned by now: the rune goes where it looks)
        runeAt = TerrainBelow(c, GroundAhead(c, 1.8f));
        lumRuneBare = LumAround(c, runeAt, kRuneBox);
        c.metric("luminance without the rune", lumRuneBare, "/255", false);
        return true;
    });
    s.step("a rune", 5.0, [](ScenarioCtx& c) {
        LookAtRune();
        SubmitRune(c);
        if (c.t < 0.5) return false;
        lumRune = LumAround(c, runeAt, kRuneBox);
        c.metric("luminance on the rune", lumRune, "/255", false);
        c.gt("the rune is drawn", WardFx_RunesDrawn(), 0.5);
        c.gt("the rune brightens the ground", lumRune - lumRuneBare, 2.0);
        return true;
    });
    s.step("a triggered rune flashes", 5.0, [](ScenarioCtx& c) {
        LookAtRune();
        static bool fired = false;
        if (!fired) { WardFx_RuneTrigger(2); fired = true; }
        SubmitRune(c);
        if (c.t < 0.05) return false;
        lumFlash = LumAround(c, runeAt, kRuneBox);
        c.metric("luminance on the rune, triggered", lumFlash, "/255", false);
        c.gt("the trigger brightens the rune", lumFlash - lumRune, 2.0);
        foliageEnabled = true;
        return true;
    });
}
