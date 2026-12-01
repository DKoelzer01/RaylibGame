// visual/spellfx (#2703): a spell's client effects. Seed 42 starts at night; the player stands at the start looking down
// at the ground ahead. A SpellFx Light (8 m for 3 s, the light token's fire colour) 1 m above the ground 3 m ahead lights
// it: the ground's luminance goes up, and comes back once the light runs out. SpellFx Deliver bursts the burn, chill,
// heal and light codes' particles there one after another; an unknown code is ignored.
#include "scenario.h"
#include "locallights.h"
#include "particles.h"
#include "player.h"
#include "spellfx.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
double GroundLum() { // the lower middle of the screen, mean luminance 0..255 (as visual/lamps)
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* px = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = (int)(im.height * 0.5f); y < (int)(im.height * 0.9f); y += 2)
        for (int x = (int)(im.width * 0.2f); x < (int)(im.width * 0.8f); x += 2) { const Color c = px[y * im.width + x]; sum += 0.2126 * c.r + 0.7152 * c.g + 0.0722 * c.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
void LookDown() {
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(player.forward, Vector3Scale(player.up, Vector3DotProduct(player.forward, player.up))));
    player.forward = Vector3Normalize(Vector3Subtract(Vector3Scale(ahead, 0.8f), Vector3Scale(player.up, 0.6f)));
}
// 1 m above the ground 3 m ahead of the player, body-local.
Vector3 Ahead(ScenarioCtx& c) {
    const Vector3 eye = (player.position - c.world.renderOrigin).toFloat();
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(player.forward, Vector3Scale(player.up, Vector3DotProduct(player.forward, player.up))));
    const Vector3 d = Vector3Normalize(c.body->toLocal(Vector3Add(eye, Vector3Scale(ahead, 3.0f))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f);
}
double lumOff = 0.0, lumOn = 0.0;
// Mean luminance in a `half`-pixel square around where the ground under body-local `local` shows on screen.
double LumAround(ScenarioCtx& c, Vector3 local, int half) {
    const float r = Vector3Length(local);
    const Vector3 ground = Vector3Scale(local, (r - 1.0f) / r); // (Ahead is 1 m up)
    const Vector2 px = GetWorldToScreen(c.body->toWorld(ground), c.world.camera);
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* p = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = std::max(0, (int)px.y - half); y < std::min(im.height, (int)px.y + half); ++y)
        for (int x = std::max(0, (int)px.x - half); x < std::min(im.width, (int)px.x + half); ++x) { const Color k = p[y * im.width + x]; sum += 0.2126 * k.r + 0.7152 * k.g + 0.0722 * k.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
Vector3 scorchAt{};
// The drawn terrain under body-local `local` (a ray down from 2 m above it): the field's elevation can sit tens of cm
// under the meshed surface, and a ring lifted only 0.15 m off it is hidden by the depth test.
Vector3 TerrainBelow(ScenarioCtx& c, Vector3 local) {
    const Vector3 up = Vector3Normalize(local);
    const Ray ray{ c.body->toWorld(Vector3Add(local, Vector3Scale(up, 2.0f))), Vector3Negate(c.body->dirToWorld(up)) };
    TerrainHit hit;
    return RaycastTerrain(c.world, ray, 6.0f, hit) && hit.planetoid == c.body ? hit.local : local;
}
// Mean luminance over the screen box of a ground circle of `radius` m around body-local `centre`.
double LumRingBox(ScenarioCtx& c, Vector3 centre, float radius) {
    const Vector3 up = Vector3Normalize(centre);
    const Vector3 ref = fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(up, ref)), az = Vector3CrossProduct(up, ax);
    float x0 = 1e9f, y0 = 1e9f, x1 = -1e9f, y1 = -1e9f;
    for (int k = 0; k < 8; ++k) {
        const float t = 2.0f * PI * k / 8.0f;
        const Vector3 p = Vector3Add(centre, Vector3Add(Vector3Scale(ax, cosf(t) * radius), Vector3Scale(az, sinf(t) * radius)));
        const Vector2 s = GetWorldToScreen(c.body->toWorld(p), c.world.camera);
        x0 = std::min(x0, s.x); y0 = std::min(y0, s.y); x1 = std::max(x1, s.x); y1 = std::max(y1, s.y);
    }
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* p = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = std::max(0, (int)y0); y < std::min(im.height, (int)y1); ++y)
        for (int x = std::max(0, (int)x0); x < std::min(im.width, (int)x1); ++x) { const Color k = p[y * im.width + x]; sum += 0.2126 * k.r + 0.7152 * k.g + 0.0722 * k.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
// 1 m above the ground `dist` m ahead and `side` m to the player's right (the table's row of effects), body-local.
Vector3 AheadSide(ScenarioCtx& c, float side, float dist = 4.0f) {
    const Vector3 eye = (player.position - c.world.renderOrigin).toFloat();
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(player.forward, Vector3Scale(player.up, Vector3DotProduct(player.forward, player.up))));
    const Vector3 right = Vector3Normalize(Vector3CrossProduct(ahead, player.up));
    const Vector3 d = Vector3Normalize(c.body->toLocal(Vector3Add(eye, Vector3Add(Vector3Scale(ahead, dist), Vector3Scale(right, side)))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f);
}
}

// visual/spellfx-table (#2770): every row of resources/data/spellfx.txt, by day. A burn's scorch mark darkens the ground
// ahead; then each code bursts in a row across the view (a mark under those that have one); a volley of 40 burns in one
// frame stays within the spell particle budget; the marks are gone once their life has run out; a burst's ring brightens
// the ground it lies on.
SCENARIO("visual/spellfx-table") {
    s.tags = { "visual", "magic", "planet" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.step("stand at the start", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellFx_Clear();
        Particles_Clear();
        return true;
    });
    s.step("look down, unmarked", 10.0, [](ScenarioCtx& c) {
        LookDown();
        c.waitingFor("the world idle and the ground ahead on screen");
        if (c.t < 0.6 || !WorldIdle()) return false;
        // (the camera has turned by now: measured where the scorch will be) 1.8 m ahead, low on the screen, where the ground
        // shows between the grass blades; further off the blades hide it.
        scorchAt = AheadSide(c, 0.0f, 1.8f);
        lumOff = LumAround(c, scorchAt, 50);
        if (lumOff < 1.0) return false; // (a loading screen: black)
        c.metric("ground luminance unmarked", lumOff, "/255", false);
        return true;
    });
    s.step("a burn's scorch", 5.0, [](ScenarioCtx& c) {
        LookDown();
        c.check("burn delivered", SpellFx_Deliver("bu", *c.body, scorchAt));
        c.eq("one mark", SpellFx_MarkCount(), 1);
        return true;
    });
    s.step("the ground scorched", 5.0, [](ScenarioCtx& c) {
        LookDown();
        if (c.t < 2.0) return false; // the flames and smoke gone
        lumOn = LumAround(c, scorchAt, 50);
        c.metric("ground luminance scorched", lumOn, "/255", false);
        c.gt("the scorch is drawn", SpellFx_MarksDrawn(), 0.5);
        c.gt("the scorch darkens the ground", lumOff - lumOn, 3.0);
        return true;
    });
    s.step("every row", 15.0, [](ScenarioCtx& c) {
        LookDown();
        static std::vector<std::string> codes;
        static size_t next = 0;
        static int marksWant = 1;
        if (codes.empty()) { codes = SpellFx_Codes(); c.gt("codes in the table", (double)codes.size(), 3.5); }
        if (next < codes.size() && c.t > 0.5 * next) {
            const float side = -3.0f + 6.0f * (codes.size() > 1 ? (float)next / (codes.size() - 1) : 0.5f);
            const std::string& code = codes[next];
            c.check(TextFormat("%s delivered", code.c_str()), SpellFx_Deliver(code, *c.body, AheadSide(c, side)));
            if (SpellFx_HasMark(code)) ++marksWant;
            c.eq(TextFormat("marks after %s", code.c_str()), SpellFx_MarkCount(), marksWant);
            ++next;
        }
        return next == codes.size() && c.t > 0.5 * next + 1.5;
    });
    s.step("a volley within the budget", 5.0, [](ScenarioCtx& c) {
        LookDown();
        Particles_Clear();
        for (int i = 0; i < 40; ++i) SpellFx_Deliver("bu", *c.body, Ahead(c));
        c.metric("particles from 40 burns in a frame", Particles_Count(), "", false);
        c.check("the volley is capped", Particles_Count() <= 300, TextFormat("%d particles", Particles_Count()));
        c.gt("the volley shows", Particles_Count(), 100.0);
        return true;
    });
    s.step("marks run out", 5.0, [](ScenarioCtx& c) {
        LookDown();
        if (c.t < 0.5) return false;
        c.gt("marks before", SpellFx_MarkCount(), 0.5);
        SpellFx_Update(601.0f); // past any mark's life (600 s at most)
        c.eq("marks after their life", SpellFx_MarkCount(), 0);
        return true;
    });
    // (#2808) A burst's ring on the drawn ground 3 m ahead (on the field's elevation it sat under the mesh and the depth
    // test hid it), 1.2 m in radius, measured over its box on screen (the grass hides parts of it). One ring lives 0.45 s,
    // so a new one every 0.6 s.
    s.step("a burst ring shows", 5.0, [](ScenarioCtx& c) {
        LookDown();
        static double lumNoRing = -1.0, lastRing = -1.0;
        static Vector3 at{};
        if (lumNoRing < 0.0) {
            if (c.t < 0.5) return false;
            at = TerrainBelow(c, AheadSide(c, 0.0f, 3.0f));
            lumNoRing = LumRingBox(c, at, 1.2f);
            c.metric("ground luminance without a ring", lumNoRing, "/255", false);
        }
        if (lastRing < 0.0 || c.t - lastRing > 0.6) {
            SpellFx_Ring(c.body, at, 12, 0xFFFFFF);
            lastRing = c.t;
        }
        if (c.t - lastRing < 0.35) return false; // grown to its radius (0.3 s), not yet faded
        const double lum = LumRingBox(c, at, 1.2f);
        c.metric("ground luminance with a ring", lum, "/255", false);
        c.gt("the ring is live", SpellFx_RingCount(), 0.5);
        c.gt("the ring brightens the ground", lum - lumNoRing, 3.0);
        return true;
    });
    s.step("rings for the camera", 4.0, [](ScenarioCtx& c) {
        LookDown();
        static double lastRing = -1.0;
        if (lastRing < 0.0 || c.t - lastRing > 0.6) {
            SpellFx_Ring(c.body, TerrainBelow(c, AheadSide(c, 0.0f, 3.0f)), 12, 0x60C0FF);
            lastRing = c.t;
        }
        return c.t > 3.0;
    });
}

SCENARIO("visual/spellfx") {
    s.tags = { "visual", "lights", "magic", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.step("stand at the start", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellFx_Clear();
        return true;
    });
    s.step("look down, unlit", 10.0, [](ScenarioCtx& c) { LookDown(); return c.t > 0.6; });
    s.step("a spell light and a burn", 5.0, [](ScenarioCtx& c) {
        LookDown();
        lumOff = GroundLum();
        c.metric("ground luminance unlit", lumOff, "/255", false);
        const Vector3 at = Ahead(c);
        const int before = Particles_Count();
        SpellFx_Light(c.body, at, 80, 30, 0xFF8030); // light 80 30: 8 m, 3 s
        c.check("burn has particles", SpellFx_Deliver("bu", *c.body, at));
        c.check("an unknown code is ignored", !SpellFx_Deliver("zz", *c.body, at));
        c.eq("one spell light", SpellFx_LightCount(), 1);
        c.gt("particles emitted", Particles_Count() - before, 0.5);
        return true;
    });
    s.step("the ground lit", 5.0, [](ScenarioCtx& c) {
        LookDown();
        if (c.t < 0.6) return false;
        lumOn = GroundLum();
        c.metric("ground luminance lit", lumOn, "/255", false);
        c.gt("local lights uploaded", LocalLights_Count(), 0.5);
        c.gt("the spell light brightens the ground", lumOn - lumOff, 4.0);
        return true;
    });
    s.step("chill, heal and light bursts", 10.0, [](ScenarioCtx& c) {
        LookDown();
        static const char* codes[] = { "ch", "he", "li" };
        static int next = 0;
        const Vector3 at = Ahead(c);
        if (next < 3 && c.t > 0.4 * next) {
            const int before = Particles_Count();
            c.check(TextFormat("%s has particles", codes[next]), SpellFx_Deliver(codes[next], *c.body, at) && Particles_Count() > before);
            ++next;
        }
        return next == 3 && c.t > 1.0;
    });
    s.step("the light runs out", 5.0, [](ScenarioCtx& c) {
        LookDown();
        c.waitingFor("3 s after the cast");
        if (SpellFx_LightCount() > 0) return false;
        if (c.t < 0.3) return false; // (a frame or two for the upload)
        const double lum = GroundLum();
        c.metric("ground luminance after", lum, "/255", false);
        c.check("dark again", lum < lumOn - 2.0, TextFormat("%.1f vs lit %.1f", lum, lumOn));
        return true;
    });
}
