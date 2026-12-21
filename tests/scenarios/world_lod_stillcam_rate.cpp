// world/lod-stillcam-rate (#1579, task 939): the LOD rate-limit with a still camera applies to all zoom levels.
// A still camera (under 1 m) re-selects at most 10 times a second while builds are in flight (an idle pipeline selects
// at once: the view's last nodes are drawn without the 0.1 s wait). Without the world.cpp change, ~60 selections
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
    double t0 = 0, tEnd = 0;
    long long sEnd = 0;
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

    // The limit holds while builds are in flight (the arriving-builds storm); once the pipeline is idle the last selection
    // runs at once. So the window is the busy time after the step: every frame marked dirty like an arriving build.
    s.step("still frames while builds arrive", 30.0, [](ScenarioCtx& c) {
        c.camera(S.eye, S.target, S.up);
        const double now = GetTime(); // wall-clock: selections per real second (10 Hz limit is wall-time based)
        if (!WorldIdle()) {
            if (S.window == 0) { S.t0 = now; S.s0 = LodSelectsOf(c.body->id); }
            ++S.window;
            S.tEnd = now; S.sEnd = LodSelectsOf(c.body->id);
            c.body->lodDirty = true; // what arriving builds do every frame while streaming (deterministic here)
            return false;
        }
        if (S.window < 10) return false; // not yet busy
        const double elapsed = S.tEnd - S.t0, n = (double)(S.sEnd - S.s0);
        c.metric("busy frames in the window", (double)S.window, "frames");
        c.metric("busy wall time in the window", elapsed, "s");
        c.metric("LOD selections in the window", n, "selects");
        c.metric("selections per second while builds arrive", n / std::max(elapsed, 0.3), "selects/s");
        // Unlimited, every busy frame selects (n == frames). The 10 Hz limit gives ~8 per second; each short idle between
        // build batches adds one at once, so the bound is half the frames, not 10 Hz exactly.
        c.lt("selections per busy frame", n / (double)S.window, 0.6);
        return true;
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
