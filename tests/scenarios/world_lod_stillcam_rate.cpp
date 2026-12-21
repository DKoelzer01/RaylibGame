// world/lod-stillcam-rate (#1579, task 939): the LOD rate-limit with a still camera applies to all zoom levels.
// A still camera (under 1 m) re-selects at most 10 times a second. Without the world.cpp change, ~60 selections
// occur in 60 still frames instead of about 10 (10 Hz).
#include "scenario.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

long long LodSelectsOf(uint64_t bodyId); // world.cpp

namespace {
struct State {
    Vector3 eye, target, up;
    int window = 0, hold = 0;
    long long s0 = 0, c0 = 0;
    double t0 = 0;
    bool placed = false, converged = false;
} S;
}

SCENARIO("world/lod-stillcam-rate") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 240.0;

    s.step("settle, then step 40 m", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.t < 1.0 || !WorldIdle()) return false;
        const long long before = LodSelectsOf(c.body->id);
        if (!S.placed) {
            const Vector3 feet = c.body->toLocalD(player.position).toFloat();
            const Vector3 up = Vector3Normalize(feet);
            const Vector3 out = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            S.eye = Vector3Add(feet, Vector3Add(Vector3Scale(up, 2.0f), Vector3Scale(out, 40.0f)));
            S.target = Vector3Add(feet, Vector3Add(Vector3Scale(out, 30.0f), Vector3Scale(out, 40.0f)));
            S.up = up;
            S.placed = true;
            S.s0 = before; // the 40 m step's own selection and the builds it brings count in the window
            S.window = 0;
        }
        c.camera(S.eye, S.target, S.up);
        return true;
    });

    s.step("60 still frames", 15.0, [](ScenarioCtx& c) {
        c.camera(S.eye, S.target, S.up);
        if (S.window == 0) S.t0 = GetTime(); // wall-clock: selections per real second (10 Hz limit is wall-time based)
        c.body->lodDirty = true; // what arriving builds do every frame while streaming (deterministic here)
        if (++S.window >= 60) {
            // 10 Hz: one selection per 0.1 s of the window, plus the first (the 40 m step) and one for the window's edge.
            const double elapsed = GetTime() - S.t0, n = (double)(LodSelectsOf(c.body->id) - S.s0); // wall-clock: selections per real second (10 Hz limit is wall-time based)
            c.metric("LOD selections in the 60-frame window", n, "selects");
            c.lt("selections per second over 60 still frames", n / std::max(elapsed, 0.5), 13.0);
            return true;
        }
        return false;
    });

    s.step("converge", 120.0, [](ScenarioCtx& c) {
        c.camera(S.eye, S.target, S.up);
        c.waitingFor("the view idle and covered");
        if (!S.converged) {
            // idle and no gaps for 30 frames in a row (an arriving build re-selects within 0.1 s)
            if (!WorldIdle() || GetWorldStats().lodUncovered != 0) { S.hold = 0; return false; }
            if (++S.hold < 30) return false;
            c.eq("lodUncovered after convergence", (double)GetWorldStats().lodUncovered, 0.0);
            S.converged = true;
            S.c0 = LodSelectsOf(c.body->id);
            S.hold = 0;
            return false;
        }
        if (++S.hold >= 30) {
            c.eq("selections over 30 still frames", (double)(LodSelectsOf(c.body->id) - S.c0), 0.0);
            return true;
        }
        return false;
    });
}
