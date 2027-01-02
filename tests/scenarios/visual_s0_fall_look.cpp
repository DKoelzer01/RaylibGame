 // visual/s0-fall-look (#6033): three stills of the real S0 fall from fixed cameras - close (~10 m), about 30 m and far
// (~100 m) - at one forced daylight sun, plus an 8 s kept clip of the 30 m view (c.cue() then hold, kept by
// keepCapture) so the motion of the falling water can be judged, for a person to judge the fall trial by eye. Run it
// twice, with RAYLIBGAME_FALL_TRIAL=1 set outside the scenario and without it, with RAYLIBGAME_SLIDE_SHOTS=DIR: both
// runs use the same cameras and sun (the scenario sets neither the trial nor its own sun per run), so DIR gets the
// same three fall_close / fall_30m / fall_far pictures with the trial on and off. Picture only: no checks, no assertions.
// No --day: it pins a persistent sunOverride over the start (main.cpp benchDay) that overwrites DaySun every frame,
// leaving the fall at night; DaySun alone sets the sun high at the fall.
// No step requires WorldIdle(): the harness pauses a step deadline while the world is not idle, so requiring it
// hung the first step for 1300 s sim (#6033). Ready() waits only on the tick and drawn frames, and after 120 s sim
// shoots anyway, noting which condition was still false.
#include "scenario.h"
#include "s0surface.h"
#include "s0world.h"
#include "weather.h"
#include "world.h"
#include <cmath>
#include <raymath.h>

namespace {

// The capture camera's fall (GPU job 1932, as in world/s0-window-falls): a real river over a 6.9 m step.
constexpr Vector3 kFallSpawn = { -0.0217068f, 0.3338621f, 0.9423720f }, kFallToward = { -0.0222400f, 0.3338621f, 0.9423595f };

// SetMaker resets the world, so it must run once, not on every poll of the step.
bool gMakerSet = false;

// The falls pictures by day, wherever on the planet the camera is: 45 degrees or more up, from the camera's side.
void DaySun(ScenarioCtx& c, Vector3 eye, Vector3 target) {
    const Vector3 up = Vector3Normalize(target);
    Vector3 back = Vector3Subtract(eye, target);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(up, Vector3DotProduct(back, up))));
    const Vector3 localSun = Vector3Normalize(Vector3Add(Vector3Scale(up, 0.8f), Vector3Scale(back, 0.6f)));
    static bool heightLogged = false;
    if (!heightLogged) { // the sun's height over the local horizon, once (53.1 deg: 0.8 up / 0.6 back)
        heightLogged = true;
        c.note(TextFormat("sun height over the local horizon: %.1f deg", asinf(Vector3DotProduct(localSun, up)) * 57.29578f));
    }
    Weather_Force((int)WeatherKind::Clear);
    c.world.sunDirection = c.body->dirToWorld(localSun);
}

Vector3 GroundAt(ScenarioCtx& c, Vector3 dir, float height) {
    dir = Vector3Normalize(dir);
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir) + height);
}

// `along` metres from the fall towards the spawn's side, `height` metres over the ground there, looking at the fall.
void LookFrom(ScenarioCtx& c, float along, float height) {
    const Vector3 up = Vector3Normalize(kFallToward);
    const Vector3 side = Vector3Normalize(Vector3Subtract(Vector3Normalize(kFallSpawn),
        Vector3Scale(up, Vector3DotProduct(Vector3Normalize(kFallSpawn), up))));
    const Vector3 eye = GroundAt(c, Vector3Add(up, Vector3Scale(side, along / c.field->radius)), height);
    const Vector3 target = GroundAt(c, up, 1.0f);
    c.camera(eye, target, up);
    DaySun(c, eye, target);
}

// True once the fall has ticked and drawn frames and minT sim seconds have passed. Never waits on WorldIdle():
// after 120 s sim it notes which condition was still false and returns true, so the step shoots anyway.
bool Ready(ScenarioCtx& c, double minT) {
    const s0world::World* w = s0world::Active();
    const long long tick = w && w->view().now ? (long long)w->view().now->tick : -1LL;
    const long frames = (long)s0surface::Window().frames;
    const bool idle = WorldIdle();
    if (tick >= 40 && frames > 20 && c.t >= minT) return true;
    if (c.t >= 120.0) {
        c.note(TextFormat("shooting anyway at t=%.1f sim: tick %lld (>= 40: %d), frames %ld (> 20: %d), WorldIdle %d",
                          c.t, tick, tick >= 40, frames, frames > 20, (int)idle));
        return true;
    }
    c.waitingFor(TextFormat("tick >= 40 (now %lld), frames > 20 (now %ld), %.1f s of step", tick, frames, minT));
    return false;
}

} // namespace

SCENARIO("visual/s0-fall-look") {
    s.tags = { "visual", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--no-hud" }; // no --day: its sunOverride pins the sun over the start, night at the fall (see header)
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 900.0;
    s.needsRender = true;
    s.step("to the real fall", 180.0, [](ScenarioCtx& c) {
        if (!gMakerSet) { // camera first, then the maker once (as world/s0-window-falls)
            LookFrom(c, 27.0f, 9.0f);
            if (c.t < 3.0) return false;
            s0world::SetMaker(s0world::PlanetMaker());
            s0surface::gNoWindowTilesForTest = false;
            gMakerSet = true;
            return false; // next poll waits on Ready, without resetting the world
        }
        LookFrom(c, 27.0f, 9.0f);
        if (!Ready(c, 3.0)) return false;
        c.note("the real fall is drawn; shooting close, 30 m and far at the same sun");
        return true;
    });
    s.step("close", 180.0, [](ScenarioCtx& c) {
        LookFrom(c, 9.0f, 6.0f);
        if (!Ready(c, 2.0)) return false;
        c.grab("fall_close");
        return true;
    });
    s.step("about 30 m", 180.0, [](ScenarioCtx& c) {
        LookFrom(c, 27.0f, 9.0f);
        if (!Ready(c, 2.0)) return false;
        c.grab("fall_30m");
        return true;
    });
    s.step("30 m clip", 60.0, [](ScenarioCtx& c) {
        static bool cued = false;
        static double cuedAt = 0.0;
        LookFrom(c, 27.0f, 9.0f);
        if (!Ready(c, 2.0)) return false;
        if (!cued) { c.cue(); cued = true; cuedAt = c.t; } // the kept recording starts here
        return c.t - cuedAt >= 8.0; // 8 s of the falling water from the 30 m view
    });
    s.step("far", 180.0, [](ScenarioCtx& c) {
        LookFrom(c, 100.0f, 22.0f);
        if (!Ready(c, 2.0)) return false;
        c.grab("fall_far");
        c.keepCapture("the three fall stills (#6033): for a person to judge");
        return true;
    });
}
