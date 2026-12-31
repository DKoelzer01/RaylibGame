// lod/split-phases (#5302): with RAYLIBGAME_LOD_SPLIT=1 the selection runs over three frames
// (collect+request, keep+draw, free sweep). Flying 300 frames at 2 m a frame, the split must
// actually dispatch phases, the draw list must stay populated, and uncovered desired nodes in
// steady flight must stay low (the cap of 96 requests a selection is unchanged).
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {
struct State { Vector3 home{}, axis{}; long frames = 0; int worst = 0; long badDraw = 0; int passesAtFlightStart = 0; } S;
constexpr long kFlightFrames = 300, kSteadyFrom = 150;
constexpr float kMetresPerFrame = 2.0f, kHeight = 1300.0f;

void Fly(ScenarioCtx& c, long f) {
    const float R = c.field->radius;
    const float a = (float)f * kMetresPerFrame / (R + kHeight);
    const Vector3 dir = Vector3RotateByAxisAngle(S.home, S.axis, a);
    const Vector3 ahead = Vector3RotateByAxisAngle(S.home, S.axis, a + 400.0f / R);
    const Vector3 eye = Vector3Scale(dir, R + kHeight);
    const Vector3 target = Vector3Scale(ahead, R + c.field->elevation(ahead));
    c.camera(eye, target, dir);
}
}

SCENARIO("lod/split-phases") {
    s.tags = { "perf", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--fps", "30", "--lod", "2.5", "--preload", "300", "--cache-verts", "100000" };
    s.env = { { "RAYLIBGAME_LOD_SPLIT", "1" } };
    s.record = false;
    s.timeout = 180.0;

    s.step("settle", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        S.home = c.field->findSpawnDir(c.body->seed);
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(S.home, fabsf(S.home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(S.home, t1);
        float bestE = -1e30f; Vector3 peak = Vector3Add(S.home, Vector3Scale(t1, 1e-3f));
        for (float a = -8000.0f; a <= 8000.0f; a += 200.0f)
            for (float b = -8000.0f; b <= 8000.0f; b += 200.0f) {
                if (a * a + b * b < 2000.0f * 2000.0f) continue;
                const Vector3 d = Vector3Normalize(Vector3Add(S.home, Vector3Add(Vector3Scale(t1, a / c.field->radius), Vector3Scale(t2, b / c.field->radius))));
                const float e = c.field->elevation(d);
                if (e > bestE) { bestE = e; peak = d; }
            }
        S.axis = Vector3Normalize(Vector3CrossProduct(S.home, peak));
        return true;
    });
    s.step("the first view loaded", 60.0, [](ScenarioCtx& c) {
        Fly(c, 0);
        c.waitingFor("the view 1300 m up built (an idle world)");
        return c.t > 1.0 && WorldIdle();
    });
    s.step("fly 300 frames at 2 m a frame", 120.0, [](ScenarioCtx& c) {
        if (S.frames == 0) {
            S.passesAtFlightStart = GetWorldStats().lodSweepPasses;
            // Flight-only part worsts: reset the body's maxima before the first flight frame.
            c.body->lodMaxPhase1Ms = c.body->lodMaxKeepDrawMs = c.body->lodMaxSweepWalkMs = c.body->lodMaxSweepFreesMs = 0.0;
        }
        Fly(c, S.frames);
        // Every drawn chunk must still be a live node of this body (no stale pointers while a phase is pending).
        for (Chunk* ch : c.body->drawList) if (c.body->nodes.find(ch->key) == c.body->nodes.end()) ++S.badDraw;
        if (S.frames >= kSteadyFrom) S.worst = std::max(S.worst, GetWorldStats().lodUncovered);
        if (++S.frames < kFlightFrames) return false;
        c.metric("worst uncovered desired nodes in steady flight", S.worst, "nodes");
        c.metric("split-selection phase dispatches", (double)GetWorldStats().lodSplitPhases, "phases");
        const int flightPasses = GetWorldStats().lodSweepPasses - S.passesAtFlightStart;
        c.metric("complete sliced free-sweep passes in flight", (double)flightPasses, "passes");
        c.metric("worst phase 1 (collect+request) in flight", c.body->lodMaxPhase1Ms, "ms");
        c.metric("worst keep/draw (phase 2) in flight", c.body->lodMaxKeepDrawMs, "ms");
        c.metric("worst sweep walk in flight", c.body->lodMaxSweepWalkMs, "ms");
        c.metric("worst sweep frees in flight", c.body->lodMaxSweepFreesMs, "ms");
        c.metric("nodes alive at end of flight", (double)GetWorldStats().nodes, "nodes");
        c.lt("worst uncovered desired nodes in steady flight (nodes)", S.worst, 8.0);
        c.gt("split-selection phase dispatches (0 with the switch off)", (double)GetWorldStats().lodSplitPhases, 100.0);
        c.eq("drawn chunks missing from the body node map", S.badDraw, 0);
        c.gt("complete sliced free-sweep passes in 10 s of flight (at least one per 1.5 s)", (double)flightPasses, 6.0);
        return true;
    });
}
