// water/sun-glint (#3420): the capture view of a low sun toward the camera over the sea - a column raised out of the water,
// then the eye held 20, 150 and 500 m from it, so a person can A/B the glint against the screen-space reflections. The
// nearest shore to the start, as water/beach walks for it. Only sim facts are checked; the look is kept for a person.
#include "scenario.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State {
    bool cued = false;
    Vector3 up{}, out{}, along{}, colDir{};
    double viewT0 = -1.0;
    int view = 0;
} S;
}

SCENARIO("water/sun-glint") {
    s.tags = { "water", "light" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 240.0;
    s.expectNoClip = true;
    s.env = { { "FLUID_CPU", "1" } };

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("idle world"); return c.T >= 2.0 && WorldIdle(); });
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
                    best = d; S.up = prev;
                    const Vector3 sea = dd;
                    S.out = Vector3Normalize(Vector3Subtract(sea, S.up));   // toward the sea, along the ground
                    S.along = Vector3Normalize(Vector3CrossProduct(S.up, S.out));
                    break;
                }
                prev = dd;
            }
        }
        if (best > 1e29f) { c.fail("no shore"); return true; }
        c.metric("nearest shore (m)", best, "m");
        return true;
    });
    s.step("raise a column over the sea", 30.0, [](ScenarioCtx& c) {
        const float R = c.field->radius;
        S.up = Vector3Normalize(S.up);
        S.colDir = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(S.out, 25.0f)));
        TerrainEdit e{};
        e.center = Vector3Scale(S.colDir, R + 8.0f);
        e.radius = 12.3f;
        e.fill = true;
        e.box = true;
        e.half = { 1.5f, 12.0f, 1.5f };
        e.ax = S.along;
        e.ay = S.up;
        e.az = S.out;
        e.paint = -1;
        ApplyTerrainEdits(*c.body, &e, 1, EditCause::Test);
        WorldIdle();
        c.gt("column solid 18 m up", c.body->densityAt(Vector3Scale(S.colDir, R + 18.0f)), ISO_LEVEL);
        return true;
    });
    s.step("sun and three views", 120.0, [](ScenarioCtx& c) {
        const float R = c.field->radius;
        c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(S.out, cosf(7.0f * DEG2RAD)), Vector3Scale(S.up, sinf(7.0f * DEG2RAD)))));
        Weather_Force((int)WeatherKind::Clear);
        const Vector3 target = Vector3Scale(S.colDir, R + 2.0f);
        const float dists[3] = { 20.0f, 150.0f, 500.0f };
        if (S.viewT0 < 0.0 || c.T - S.viewT0 >= 4.0) {
            if (!S.cued) { c.cue(); S.cued = true; }
            S.viewT0 = c.T;
            ++S.view;
            if (S.view > 3) return true;
        }
        const int i = S.view - 1;
        const Vector3 camBase = Vector3Normalize(Vector3Add(Vector3Scale(S.up, R), Vector3Scale(S.out, 25.0f - dists[i])));
        const Vector3 eye = Vector3Scale(camBase, R + fmaxf(0.0f, c.field->elevation(camBase)) + 2.0f);
        c.camera(eye, target, S.up);
        return c.T - S.viewT0 < 4.0;
    });
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("sun-facing glint, 20/150/500 m (#3420): A/B glint/SSR"); return true; });
}
