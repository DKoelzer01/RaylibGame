// water/shore-lod (#4898): the same shore from three heights, so a before/after capture shows how the water's edge meets the ground
// at the fine and the coarse levels of detail (generated water's coarse-first sampling). The nearest shore to the start as
// water/beach finds it; the camera at 2 m (beach), 150 m and 900 m above the waterline, looking at it from inland. Kept for a
// person to judge: look for popping, gaps or a shore line that steps.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State { bool found = false; Vector3 land{}, sea{}; double idleAt = -1.0; } S;
// The eye `h` m over the shore, `back` m inland of it, looking at the waterline; waits for an idle world, then 4 s.
bool LookFromAbove(ScenarioCtx& c, float h, float back) {
    if (!S.found) return true;
    const float R = c.field->radius;
    const Vector3 up = Vector3Normalize(S.land);
    const Vector3 out = Vector3Normalize(Vector3Subtract(S.sea, S.land));
    const Vector3 inland = Vector3Normalize(Vector3Subtract(Vector3Scale(S.land, R), Vector3Scale(out, back)));
    const Vector3 eye = Vector3Scale(inland, R + std::max(0.0f, c.field->elevation(inland)) + h);
    const Vector3 target = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(S.land, R), Vector3Scale(out, 2.0f))), R);
    c.camera(eye, target, up);
    c.waitingFor("the shore built (an idle world), then 4 s");
    if (S.idleAt < 0.0 && c.t > 1.0 && WorldIdle()) { S.idleAt = c.t; c.cue(); }
    if (S.idleAt >= 0.0 && c.t > S.idleAt + 4.0) { S.idleAt = -1.0; return true; }
    return false;
}
}

SCENARIO("water/shore-lod") {
    s.tags = { "water", "light" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 420.0;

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
                if (c.field->elevation(dd) < -0.5f) { best = d; S.found = true; S.land = prev; S.sea = dd; break; }
                prev = dd;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", S.found)) { c.fail("no shore"); return true; }
        c.metric("nearest shore from the start (m)", best, "m");
        return true;
    });
    s.step("beach, 2 m up", 120.0, [](ScenarioCtx& c) { return LookFromAbove(c, 2.0f, 12.0f); });
    s.step("150 m up", 120.0, [](ScenarioCtx& c) { return LookFromAbove(c, 150.0f, 100.0f); });
    s.step("900 m up", 120.0, [](ScenarioCtx& c) { return LookFromAbove(c, 900.0f, 600.0f); });
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("the same shore at three heights (#4898): for a person to judge"); return true; });
}
