// render/static-look and render/static-look-water (#4268): one bit-reproducible picture of the same scene, so before/after
// GPU captures (TAA, shadow clip, SSR) are a counted gate: two runs of one build should differ by 0 pixels.
// What is held still: the camera (fixed spot, fixed look), the sun (--sun-elev DEG, default 45; RAYLIBGAME_STATIC_SUN_ELEV
// or a --sun-elev after --scenario overrides it), the game clock (Freeze() sets gGameClock to a constant in
// Scenario_Frame; main.cpp then adds frameDt in the same frame, so the drawn clock is base + frameDt: the same every frame
// only because the step is a fixed 1/60). That covers the shader times scene.cpp takes from GameClock() (water, foliage,
// sky). NOT covered: src/engine/world.cpp:752 feeds the translucent material shader `time` from fmod(GetTime(), 3600),
// the wall clock, so a translucent part on screen can differ between runs. RAYLIBGAME_WIND=0 also disables aeolian
// erosion, so the terrain differs from a default-wind world. Also held: the weather (RAYLIBGAME_WEATHER_FORCE=0, clear), the wind (RAYLIBGAME_WIND=0),
// the animals (RAYLIBGAME_ANIMALS=0), the seed (42, fixed frame step by the scenario runner), no recording. Then
// 2 s settle, a fixed number of still frames (frame-counted, not wall-clock: the TAA jitter phase is the same), and the
// picture: shots/static-look.png (or -water) in the run folder, plus an FNV-1a hash of its pixels as a note and metric.
// The picture is read inside the frame, after the 3D view and before the HUD (#5165: a step runs before BeginDrawing,
// where the screen read gave the HUD over black on a real GPU), and the scenario fails when it is mostly black.
// Run it: $GAME --scenario render/static-look [--render-scale 50] [--aa taa] [--sun-elev 8]
#include "scenario.h"
#include "picture_views.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>

namespace {
constexpr long kHoldFrames = 90;          // still frames after the settle before the picture (TAA history, Hi-Z, shadows converge)
constexpr double kFrozenClock = 1000.0;   // the game clock every frame of the run reads
long holdStart = -1;
double idleAt = -1.0;
bool located = false;
Image grabbed{};                          // the picture, read by GrabScene inside the frame (#5165)
bool wasGrabbed = false;

void Freeze() { gGameClock = kFrozenClock; }

void GrabScene() {
    grabbed = LoadImageFromScreen();
    wasGrabbed = true;
    gScenarioGrabScene = nullptr;
}

std::string SunElev() {
    const char* e = getenv("RAYLIBGAME_STATIC_SUN_ELEV");
    return e && *e ? std::string(e) : std::string("45");
}

void Locate(ScenarioCtx& c) {
    using namespace picture_views;
    st = State{};
    st.home = c.field->findSpawnDir(c.body->seed);
    st.ax = Vector3Normalize(Vector3CrossProduct(st.home, { 0, 1, 0 }));
    st.ay = Vector3CrossProduct(st.ax, st.home);
    const float R = c.field->radius;
    st.r0 = R + c.field->elevation(st.home);
    float best = 1e30f;
    for (int k = 0; k < 16; ++k) { // the nearest shore in 16 directions (as render/picture-sanity)
        const float a = 6.2831853f * k / 16.0f;
        const Vector3 dirT = Vector3Add(Vector3Scale(st.ax, cosf(a)), Vector3Scale(st.ay, sinf(a)));
        Vector3 prev = st.home;
        for (float d = 10.0f; d < 4000.0f && d < best; d += 10.0f) {
            const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(st.home, R), Vector3Scale(dirT, d)));
            if (c.field->elevation(dd) < -0.5f) { best = d; st.shore = true; st.up = prev; st.sea = dd; break; }
            prev = dd;
        }
    }
    located = true;
}

void Cam(ScenarioCtx& c, bool water) {
    using namespace picture_views;
    if (!water) { c.camera(Pt(0, 0, 1.7f), Pt(80, 0, 1.7f), st.home); return; }
    const float R = c.field->radius;
    const Vector3 up = Vector3Normalize(st.up);
    const float e = std::max(0.0f, c.field->elevation(up));
    const Vector3 eye = Vector3Scale(up, R + e + 1.7f);
    const Vector3 outT = Vector3Normalize(Vector3Subtract(st.sea, up));
    const Vector3 target = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(up, R), Vector3Scale(outT, 600.0f))), R);
    c.camera(eye, target, up);
}

void Build(ScenarioDef& s, bool water) {
    s.tags = { "render", "world", "planet", "bakes" }; // "bakes": RAYLIBGAME_WIND=0 changes the erosion bake key, so a cold bake is expected (#2434)
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.record = false; // the recorder costs frame time and the runner takes a fixed 1/60 s step either way
    s.timeout = 240.0;
    s.args = { "--sun-elev", SunElev() }; // a --sun-elev after --scenario comes later in argv and wins
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_WIND", "0" }, { "RAYLIBGAME_ANIMALS", "0" } };

    s.step("settle", 60.0, [](ScenarioCtx& c) {
        Freeze();
        c.waitingFor("2 s of play and an idle world");
        holdStart = -1; idleAt = -1.0; located = false; wasGrabbed = false;
        return c.T >= 2.0 && WorldIdle();
    });
    s.step("locate", 1.0, [water](ScenarioCtx& c) {
        Freeze();
        Locate(c);
        if (water && !c.check("a sea shore within 4 km of the start", picture_views::st.shore)) c.fail("no shore");
        return true;
    });
    s.step("settle the view", 60.0, [water](ScenarioCtx& c) {
        Freeze();
        Cam(c, water);
        c.waitingFor("the view's terrain built (an idle world), then 2 s");
        if (idleAt < 0 && c.t > 1.0 && WorldIdle()) idleAt = c.t;
        return idleAt >= 0 && c.t > idleAt + 2.0;
    });
    s.step("hold still, then the picture", 60.0, [water](ScenarioCtx& c) {
        Freeze();
        Cam(c, water);
        player.velocity = Vector3Subtract(player.velocity, player.groundVelocity(c.world)); // (#5165) at rest on the ground
        if (holdStart < 0) holdStart = c.frame;
        if (c.frame - holdStart < kHoldFrames) return false;
        if (!wasGrabbed) { gScenarioGrabScene = GrabScene; return false; } // read in this frame's draw, judged next step call
        Image im = grabbed;
        grabbed = Image{};
        if (!im.data || im.width <= 0 || im.height <= 0) { UnloadImage(im); c.note("static-look: no picture (nothing drawn): hash skipped"); c.fail("static-look: nothing was drawn (LoadImageFromScreen returned no pixels), no picture written"); return true; }
        if (im.format != PIXELFORMAT_UNCOMPRESSED_R8G8B8A8) ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
        uint64_t h = 1469598103934665603ull; // FNV-1a over the RGBA bytes
        const unsigned char* px = (const unsigned char*)im.data;
        const size_t n = (size_t)im.width * (size_t)im.height * 4;
        for (size_t i = 0; i < n; ++i) { h ^= px[i]; h *= 1099511628211ull; }
        const std::string dir = Scenario_RunDir() + "/shots";
        std::error_code ec;
        std::filesystem::create_directories(dir, ec);
        const std::string path = dir + (water ? "/static-look-water.png" : "/static-look.png");
        const bool ok = ExportImage(im, path.c_str());
        char hex[32];
        snprintf(hex, sizeof hex, "%016llx", (unsigned long long)h);
        c.note(std::string("static-look picture ") + path + (ok ? "" : " (WRITE FAILED)") + " " + std::to_string(im.width) + "x" + std::to_string(im.height) + " hash " + hex);
        c.check("the picture was written", ok);
        size_t black = 0; // (#5165) a 3D view that was not drawn reads back black
        for (size_t i = 0; i < n; i += 4) black += px[i] <= 4 && px[i + 1] <= 4 && px[i + 2] <= 4;
        const double blackShare = (double)black / (double)(n / 4);
        c.metric("picture black share", blackShare, "");
        c.check("the picture is not mostly black (the 3D view was drawn)", blackShare < 0.9, "black share " + std::to_string(blackShare));
        c.metric("picture hash (low 32 bits, compare two runs)", (double)(h & 0xffffffffull), "");
        UnloadImage(im);
        return true;
    });
}
}

SCENARIO("render/static-look") { Build(s, false); }
SCENARIO("render/static-look-water") { Build(s, true); }
