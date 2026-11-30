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
