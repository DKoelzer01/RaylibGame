// caves/cavern-view (#1553): a look inside the nearest large cavern (kind 4) to the start, as caves/chamber-view does for
// chambers: lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT, 60 m), four looks from 3 m over its centre (the dome, the
// pillars and the breakdown floor) and two from 0.7 r out toward its wall (the wall at the user's rules: outcrops capped,
// nothing floating). Kept for a person to judge.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct State { bool found = false; Vector3 at{}, up{}, e1{}, e2{}; float r = 0.0f; Vector3 eyes[6]{}; bool eyeSet[6]{}; double lastBuiltLog = 0.0; } S;

// (#2502) Pillars and boulders stand in the cavern: the planned eye can be inside one. The nearest spot with 2 m of open
// space around it (rings out to 12 m at four heights); the planned eye if there is none (the no-clip check then says so).
Vector3 FreeEye(const DensityField& f, Vector3 want, Vector3 up, Vector3 e1, Vector3 e2) {
    auto open = [&](Vector3 p) { return f.density(p, nullptr) < ISO_LEVEL; };
    auto clear = [&](Vector3 p) {
        if (!open(p)) return false;
        for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b)
                for (int u = -1; u <= 1; ++u) {
                    if (a == 0 && b == 0 && u == 0) continue;
                    const int n = (a != 0) + (b != 0) + (u != 0);
                    if (n == 2) continue; // the 6 axes and the 8 corners: 14 directions
                    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Add(Vector3Scale(e1, (float)a), Vector3Scale(e2, (float)b)), Vector3Scale(up, (float)u)));
                    if (!open(Vector3Add(p, Vector3Scale(d, 2.0f)))) return false;
                }
        return true;
    };
    if (clear(want)) return want;
    const float heights[4] = { 0.0f, 1.5f, -1.0f, 3.0f };
    for (int r = 1; r <= 12; ++r)
        for (float h : heights)
            for (int i = 0; i < 16; ++i) {
                const float ang = 6.2831853f * (float)i / 16.0f;
                const Vector3 side = Vector3Add(Vector3Scale(e1, cosf(ang)), Vector3Scale(e2, sinf(ang)));
                const Vector3 p = Vector3Add(Vector3Add(want, Vector3Scale(up, h)), Vector3Scale(side, (float)r));
                if (clear(p)) return p;
            }
    return want;
}
}

SCENARIO("caves/cavern-view") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 200.0;
    s.expectNoClip = true; // (#2502) the camera must never sit inside rock

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest cavern", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        std::vector<Vector3> at; std::vector<float> radii;
        c.field->caveMouthsList(home, 3000.0f, 4, at, &radii); // kind 4: a cavern's centre
        float best = 1e30f;
        for (size_t i = 0; i < at.size(); ++i) {
            const float d = Vector3Distance(Vector3Scale(Vector3Normalize(at[i]), c.field->radius), Vector3Scale(home, c.field->radius));
            if (d < best) { best = d; S.at = at[i]; S.r = radii[i]; S.found = true; }
        }
        if (!c.check("a cavern within 3 km of the start", S.found)) { c.fail("no cavern"); return true; }
        S.up = Vector3Normalize(S.at);
        S.e1 = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.e2 = Vector3CrossProduct(S.up, S.e1);
        c.metric("cavern radius (m)", S.r, "m");
        c.metric("cavern depth under the surface (m)", c.field->radius + c.field->elevation(S.up) - Vector3Length(S.at), "m");
        c.metric("cavern distance from the start (m)", best, "m");
        return true;
    });
    // Throttled diagnostic for a step waiting on an idle world (#6148): wall-clock throttle, no deadline.
    auto logWait = [](ScenarioCtx& c, const std::string& step, bool waiting) {
        if (!waiting || c.wall - S.lastBuiltLog < 30.0) return; // wall-clock: throttles a diagnostic log, no deadline
        S.lastBuiltLog = c.wall; // wall-clock: throttle timestamp for the diagnostic log
        const WorldIdleWait w = WorldIdleWaitInfo();
        const WorldStats& s = GetWorldStats();
        c.note(TextFormat("%s wait: wall %.1f s, generation %d, foregroundBuilds %d, foregroundJobs %s, foregroundResults %d, foregroundPendingUploads %d, queuedJobs %d, runningJobs %d, pendingUploads %d, requests %lld, built %lld", step.c_str(), c.wall, w.generationActive, w.foregroundBuilds, w.foregroundJobsBusy ? "busy" : "idle", w.foregroundResults, w.foregroundPendingUploads, s.queuedJobs, s.runningJobs, s.pendingUploads, s.requests, s.built)); // wall-clock: printed in a diagnostic log line
    };
    s.step("built", 90.0, [logWait](ScenarioCtx& c) {
        if (!S.found) return true;
        const Vector3 eye = FreeEye(*c.field, Vector3Add(S.at, Vector3Scale(S.up, 3.0f)), S.up, S.e1, S.e2);
        c.camera(eye, Vector3Add(eye, Vector3Scale(S.e1, 20.0f)), S.up);
        c.waitingFor("the cavern's terrain built (an idle world)");
        logWait(c, "built", !(c.t > 2.0 && WorldIdle()));
        return c.t > 2.0 && WorldIdle();
    });
    for (int k = 0; k < 6; ++k) {
        // (the wall looks wait for the terrain at a new eye 0.7 r out: 30 s, since on fast runner runs that build took over
        // 8 s sim, #1828)
        s.step("look " + std::to_string(k), k >= 4 ? 30.0 : 8.0, [k, logWait](ScenarioCtx& c) {
            if (!S.found) return true;
            if (k == 0 && c.t < 0.05) c.cue();
            const bool wall = k >= 4; // the last two: 0.7 r out, facing the wall
            const float a = wall ? 3.1415927f * (k - 4) : 1.5707963f * k;
            const Vector3 dir = Vector3Add(Vector3Scale(S.e1, cosf(a)), Vector3Scale(S.e2, sinf(a)));
            const Vector3 want = Vector3Add(Vector3Add(S.at, Vector3Scale(S.up, 3.0f)), Vector3Scale(dir, wall ? 0.7f * S.r : 0.0f));
            if (!S.eyeSet[k]) {
                S.eyes[k] = FreeEye(*c.field, want, S.up, S.e1, S.e2);
                S.eyeSet[k] = true;
                c.metric("look " + std::to_string(k) + " eye moved (m)", Vector3Length(Vector3Subtract(S.eyes[k], want)), "m");
            }
            const Vector3 eye = S.eyes[k];
            c.camera(eye, Vector3Add(eye, Vector3Add(Vector3Scale(dir, 20.0f), Vector3Scale(S.up, wall ? 6.0f : 4.0f))), S.up);
            if (wall) logWait(c, "look " + std::to_string(k), !(c.t > 5.0 && WorldIdle()));
            if (wall && c.t < 3.0) return false; // (the terrain near the new eye builds)
            if (c.t > (wall ? 4.5 : 1.5)) c.grab("look" + std::to_string(k));
            return c.t > (wall ? 5.0 : 2.0) && (!wall || WorldIdle());
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside a large cavern (#1553): for a person to judge"); return true; });
}
