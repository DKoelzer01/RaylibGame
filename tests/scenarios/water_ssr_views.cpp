// water/ssr-views (#4886): stills for a base-vs-branch A/B of skipping the SSR opaque resolve when no body has water:
// a sea shore from the ground, the far sea from 50 km up (far pass), and the first frames the far sea is drawn after
// frames with no water at all (the planet hidden). Writes shots/*.png in the run folder; nothing is compared here.
// Each still is taken at a fixed sim time with the water clock pinned, so two builds draw the same moment.
#include "scenario.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <filesystem>
#include <string>

namespace {
struct State {
    Vector3 up{}, out{};
    bool found = false, idle = false;
    int frame = 0;
} S;

void Shot(ScenarioCtx& c, const char* name) {
    const std::string dir = Scenario_RunDir() + "/shots";
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    Image im = LoadImageFromScreen(); // the last frame drawn
    c.check(std::string("wrote ") + name, ExportImage(im, (dir + "/" + name + ".png").c_str()));
    UnloadImage(im);
}
void Ground(ScenarioCtx& c) {
    const float R = c.field->radius;
    const Vector3 eye = Vector3Normalize(Vector3Subtract(Vector3Scale(S.up, R), Vector3Scale(S.out, 8.0f)));
    const Vector3 ahead = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(S.out, 40.0f)));
    gGameClock = 500.0;
    c.camera(Vector3Scale(eye, R + std::max(0.0f, c.field->elevation(eye)) + 1.7f), Vector3Scale(ahead, R), eye);
}
// 50 km over the shore: past the far split (20 km), short of the far sphere (3 radii from the centre).
void Orbit(ScenarioCtx& c) {
    const float R = c.field->radius;
    const Vector3 target = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(S.out, 15000.0f)));
    gGameClock = 500.0;
    c.camera(Vector3Scale(S.up, R + 50000.0f), Vector3Scale(target, R), S.out);
}
// The view held until the world has been idle and the sim time reached `at`; then the still.
bool Still(ScenarioCtx& c, void (*view)(ScenarioCtx&), double at, const char* name) {
    view(c);
    if (c.t > 2.0 && WorldIdle()) S.idle = true;
    c.waitingFor("an idle world and the still's sim time");
    if (!S.idle || c.T < at) return false;
    c.metric(std::string(name) + " sim time", c.T, "s");
    Shot(c, name);
    S.idle = false;
    return true;
}
}

SCENARIO("water/ssr-views") {
    s.tags = { "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--window", "1280", "720" };
    s.needsRender = true;
    s.record = false;
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("find the nearest shore", 1.0, [](ScenarioCtx& c) {
        Weather_Force((int)WeatherKind::Clear);
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
        const float R = c.field->radius;
        float best = 4000.0f;
        for (int k = 0; k < 16; ++k) {
            const float a = 6.2831853f * k / 16.0f;
            const Vector3 dirT = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            Vector3 prev = home;
            for (float d = 10.0f; d < best; d += 10.0f) {
                const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(home, R), Vector3Scale(dirT, d)));
                if (c.field->elevation(dd) < -0.5f) {
                    best = d; S.found = true;
                    S.up = Vector3Normalize(prev);
                    S.out = Vector3Normalize(Vector3Subtract(dd, prev));
                    break;
                }
                prev = dd;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", S.found)) c.fail("no shore");
        return true;
    });
    s.step("ground level", 120.0, [](ScenarioCtx& c) { return !S.found || Still(c, Ground, 60.0, "1_ground"); });
    s.step("far sea from orbit", 180.0, [](ScenarioCtx& c) { return !S.found || Still(c, Orbit, 150.0, "2_orbit"); });
    s.step("no water, then the far sea again", 30.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Orbit(c);
        // A step runs before its frame's draw: a still here shows the frame the previous call set up.
        const int i = S.frame++;
        if (i == 30) Shot(c, "3_hidden");       // no body has water: the branch skips the resolve
        if (i == 31) Shot(c, "4_first_frame");  // the far sea's first frame back
        if (i == 32) Shot(c, "5_second_frame");
        if (i == 60) Shot(c, "6_settled");
        c.body->isActive = i >= 30;
        return i >= 60;
    });
}
