// water/ssr-views (#4886): the near-water draw with the SSR gate on a real sea - the eye 0.6 m over the water at the
// waterline, looking along the shore, so the screen-space reflections have something to show at a grazing angle.
// The nearest shore to the start: walked out from it in 16 directions in 10 m steps until the ground drops under sea
// level. Kept for a person to judge; the WaterToDraw.* unit test covers the predicate itself.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {
struct State { bool found = false; Vector3 sea{}, up{}; } S;
}

SCENARIO("water/ssr-views") {
    s.tags = { "water", "light" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 150.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("find the nearest shore", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
        const float R = c.field->radius;
        float best = 1e30f;
        for (int k = 0; k < 16; ++k) {
            const float a = 6.2831853f * k / 16.0f;
            const Vector3 dirT = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            Vector3 prev = home;
            for (float d = 10.0f; d < 4000.0f && d < best; d += 10.0f) {
                const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(home, R), Vector3Scale(dirT, d)));
                if (c.field->elevation(dd) < -0.5f) {                       // the sea (under the sea level)
                    best = d; S.found = true;
                    S.up = prev;
                    const Vector3 out = Vector3Normalize(Vector3Subtract(dd, prev));
                    S.sea = dd;
                    break;
                }
                prev = dd;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", S.found)) { c.fail("no shore"); return true; }
        c.metric("nearest shore from the start (m)", best, "m");
        return true;
    });
    s.step("facing inland, built", 60.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        const float R = c.field->radius;
        const Vector3 up = Vector3Normalize(S.up);
        const Vector3 out = Vector3Normalize(Vector3Subtract(S.sea, S.up));
        const Vector3 wl = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(out, 4.0f)));
        c.camera(Vector3Scale(wl, R + 0.6f), Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(wl, R), Vector3Scale(out, -30.0f))), R + 0.3f), up);
        c.waitingFor("the view built (an idle world), 3 s at least");
        return c.t > 3.0 && WorldIdle();
    });
    s.step("turn from inland to the lake", 10.0, [](ScenarioCtx& c) {
        // The turn from facing inland (away from the lake) to the low-over-water view, so the capture holds the whole
        // turn: the eye stays at the waterline and only the look target sweeps, set on every frame.
        if (!S.found) return true;
        const float R = c.field->radius;
        const Vector3 up = Vector3Normalize(S.up);
        const Vector3 out = Vector3Normalize(Vector3Subtract(S.sea, S.up));
        const Vector3 along = Vector3Normalize(Vector3CrossProduct(up, out));
        const Vector3 wl = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(out, 4.0f)));
        const Vector3 eye = Vector3Scale(wl, R + 0.6f);
        const Vector3 inland = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(wl, R), Vector3Scale(out, -30.0f))), R + 0.3f);
        const Vector3 final = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(wl, R), Vector3Add(Vector3Scale(along, 30.0f), Vector3Scale(out, -3.0f)))), R + 0.3f);
        const double f = std::clamp(c.t / 3.0, 0.0, 1.0);   // 3 s turn, about 180 frames
        const Vector3 target = Vector3Lerp(inland, final, (float)f);
        if (c.t < 0.02) c.cue(); // --record-on-cue: the capture starts at the turn
        c.camera(eye, target, up);
        c.waitingFor("the turn from inland to the lake");
        return c.t >= 3.0;
    });
    s.step("low over the water (reflections)", 40.0, [](ScenarioCtx& c) {
        // The eye 0.6 m over the water at the waterline, looking along the shore: the beach and the land above it stand
        // over the water, so the screen-space reflections have something to show at a grazing angle.
        if (!S.found) return true;
        const float R = c.field->radius;
        const Vector3 up = Vector3Normalize(S.up);
        const Vector3 out = Vector3Normalize(Vector3Subtract(S.sea, S.up));
        const Vector3 along = Vector3Normalize(Vector3CrossProduct(up, out));
        const Vector3 wl = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(out, 4.0f)));
        const Vector3 eye = Vector3Scale(wl, R + 0.6f);
        const Vector3 target = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(wl, R), Vector3Add(Vector3Scale(along, 30.0f), Vector3Scale(out, -3.0f)))), R + 0.3f);
        c.camera(eye, target, up);
        c.waitingFor("the water built (an idle world), then 3 s");
        static double idleAt = -1.0;
        if (idleAt < 0.0 && c.t > 1.0 && WorldIdle()) { idleAt = c.t; c.cue(); }
        return idleAt >= 0.0 && c.t > idleAt + 3.0;
    });
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("water/ssr-views: sea reflections with the SSR gate (#4886)"); return true; });
}
