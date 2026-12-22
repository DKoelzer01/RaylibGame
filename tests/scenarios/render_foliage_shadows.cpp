// render/foliage-shadows-low and -high (#4840): grass and trees receive the sun's shadow, with the sun low and high. The
// same still view is grabbed twice, with the foliage shaders' shadows on and then off (gFoliageSunShadowsOff; the terrain
// keeps its own both times), so a pixel darker in the first is shadowed foliage. Broken foliage shadow uniforms make the
// two pictures equal. Needs a real GL: the null GL draws nothing, so CI's hosted runners never run it (the unit test
// ShadowBoxUniforms.MatchTheShaderDeclarations is their part).
#include "scenario.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr long kHoldFrames = 90; // TAA history, Hi-Z and shadows converge
struct FoliageState { Vector3 home{}, eye{}, target{}; Image on{}; long hold = -1; double idleAt = -1.0; } S;

void Aim(ScenarioCtx& c) {
    gGameClock = 1000.0; // foliage sway and water read the game clock: the two pictures must differ only by the shadows
    c.camera(S.eye, S.target, S.home);
}

Image Grab() {
    Image im = LoadImageFromScreen();
    if (im.data && im.format != PIXELFORMAT_UNCOMPRESSED_R8G8B8A8) ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    return im;
}

void Build(ScenarioDef& s, const char* sunElev) {
    s.tags = { "render", "world", "planet" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.record = false;
    s.timeout = 240.0;
    s.args = { "--sun-elev", sunElev };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_WIND", "0" }, { "RAYLIBGAME_ANIMALS", "0" } };

    s.step("settle", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        gFoliageSunShadowsOff = false;
        S = FoliageState{};
        return c.T >= 2.0 && WorldIdle();
    });
    s.step("settle the view", 60.0, [](ScenarioCtx& c) {
        S.home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 }));
        const float r0 = c.field->radius + c.field->elevation(S.home);
        S.eye = Vector3Scale(S.home, r0 + 8.0f); // above the grass, looking down and out over it and the trees
        S.target = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(S.home, r0), Vector3Scale(ax, 30.0f))), r0);
        Aim(c);
        c.waitingFor("the view's terrain built (an idle world), then 2 s");
        if (S.idleAt < 0 && c.t > 1.0 && WorldIdle()) S.idleAt = c.t;
        return S.idleAt >= 0 && c.t > S.idleAt + 2.0;
    });
    s.step("foliage shadows on", 60.0, [](ScenarioCtx& c) {
        Aim(c);
        if (S.hold < 0) S.hold = c.frame;
        if (c.frame - S.hold < kHoldFrames) return false;
        S.on = Grab();
        S.hold = -1;
        gFoliageSunShadowsOff = true;
        return true;
    });
    s.step("foliage shadows off, compare", 60.0, [](ScenarioCtx& c) {
        Aim(c);
        if (S.hold < 0) S.hold = c.frame;
        if (c.frame - S.hold < kHoldFrames) return false;
        gFoliageSunShadowsOff = false;
        Image off = Grab();
        if (c.check("both pictures were grabbed", S.on.data && off.data && S.on.width == off.width && S.on.height == off.height)) {
            const unsigned char* a = (const unsigned char*)S.on.data;
            const unsigned char* b = (const unsigned char*)off.data;
            const long n = (long)off.width * off.height;
            long darker = 0, brighter = 0; // with shadows on; brighter is the noise floor (shadows never add light)
            for (long i = 0; i < n * 4; i += 4) {
                const int d = (b[i] + b[i + 1] + b[i + 2]) - (a[i] + a[i + 1] + a[i + 2]);
                if (d > 30) ++darker;
                else if (d < -30) ++brighter;
            }
            const double darkerPct = 100.0 * darker / n, brighterPct = 100.0 * brighter / n;
            c.metric("shadowed foliage pixels", darkerPct, "%");
            c.metric("pixels brighter with shadows on (noise)", brighterPct, "%");
            c.check("foliage is shadowed: over 0.5% of the picture", darkerPct - brighterPct > 0.5);
        }
        UnloadImage(off);
        UnloadImage(S.on);
        S.on = Image{};
        return true;
    });
}
}

SCENARIO("render/foliage-shadows-low") { Build(s, "12"); }
SCENARIO("render/foliage-shadows-high") { Build(s, "60"); }
