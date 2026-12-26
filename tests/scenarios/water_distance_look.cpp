// water/distance-look (#3420): the sea at three distances, for a before/after capture of the water shader's distance
// terms (ripple calming, glint lobe width, SSR bisection and fade). The nearest shore to the start; the eye over the
// beach looks out to sea from (1) 1.7 m up at the water 10-40 m out, (2) 30 m up at the water out to the horizon, and
// (3) 0.6 m over the waterline looking along the shore at a grazing angle. Kept for a person to judge.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct State { bool found = false; Vector3 up{}, out{}, along{}; } S;

// The eye `back` m inland of the waterline and `h` m over the sea level, looking `dist` m out to sea at sea level.
void Look(ScenarioCtx& c, float back, float h, float dist, float alongM) {
    const float R = c.field->radius;
    const Vector3 wl = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(S.out, 4.0f)));
    const Vector3 base = Vector3Normalize(Vector3Subtract(Vector3Scale(wl, R), Vector3Scale(S.out, back)));
    const Vector3 eye = Vector3Scale(base, R + std::max(0.0f, c.field->elevation(base)) + h); // h over the ground or the sea
    const Vector3 tgt = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(wl, R), Vector3Add(Vector3Scale(S.out, dist), Vector3Scale(S.along, alongM)))), R);
    c.camera(eye, tgt, S.up);
}
}

SCENARIO("water/distance-look") {
    s.tags = { "water", "light" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.needsRender = true;
    s.timeout = 150.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("find the nearest shore", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
        const float R = c.field->radius;
        // The shore (within 4 km) with the longest unbroken water behind it: the far views need open water to the horizon.
        float bestRun = 0.0f, bestAt = 0.0f;
        for (int k = 0; k < 16; ++k) {
            const float a = 6.2831853f * k / 16.0f;
            const Vector3 dirT = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            auto at = [&](float d) { return Vector3Normalize(Vector3Add(Vector3Scale(home, R), Vector3Scale(dirT, d))); };
            for (float d = 10.0f; d < 4000.0f; d += 10.0f) {
                if (c.field->elevation(at(d)) >= -0.5f) continue;
                float run = 0.0f;
                while (d + run < 6000.0f && c.field->elevation(at(d + run)) < -0.5f) run += 10.0f;
                if (run > bestRun) {
                    bestRun = run; bestAt = d; S.found = true;
                    S.up = at(d - 10.0f);
                    S.out = Vector3Normalize(Vector3Subtract(at(d), S.up));
                    S.along = Vector3Normalize(Vector3CrossProduct(S.up, S.out));
                }
                break;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", S.found)) { c.fail("no shore"); return true; }
        c.metric("shore distance from the start (m)", bestAt, "m");
        c.metric("unbroken water behind it (m)", bestRun, "m");
        return true;
    });
    s.step("near: 1.7 m up, water 10-40 m out", 40.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Look(c, 8.0f, 1.7f, 30.0f, 10.0f);
        c.waitingFor("the shore built (an idle world), then 3 s");
        static double idleAt = -1.0;
        if (idleAt < 0.0 && c.t > 1.0 && WorldIdle()) { idleAt = c.t; c.cue(); }
        return idleAt >= 0.0 && c.t > idleAt + 3.0;
    });
    s.step("far: 30 m up, out to the horizon", 6.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Look(c, 8.0f, 30.0f, 600.0f, 60.0f);
        return c.t > 3.0;
    });
    s.step("grazing: 0.6 m over the waterline", 6.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Look(c, -12.0f, 0.6f, 200.0f, 80.0f);
        return c.t > 3.0;
    });
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("the sea at three distances (#3420): for a person to judge"); return true; });
}
