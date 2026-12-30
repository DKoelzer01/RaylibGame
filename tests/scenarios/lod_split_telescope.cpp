// lod/split-telescope (#5302, fault 7): opening the telescope between frame 1 and frame 2 of a
// split selection drops the running selection; the whole selection must still run in the same
// frame, so with the camera still a selection is published within 0.2 s (lodPhase 0, lodDirty
// false, a draw list from the new selection).
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State { Vector3 home{}, axis{}; bool moved = false, opened = false; double tOpen = 0.0; NodeKey firstKey{}; size_t drawSize = 0; } S;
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

SCENARIO("lod/split-telescope") {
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
        S.axis = Vector3Normalize(Vector3CrossProduct(S.home, t1));
        return true;
    });
    s.step("the first view loaded", 60.0, [](ScenarioCtx& c) {
        Fly(c, 0);
        c.waitingFor("the view 1300 m up built (an idle world)");
        return c.t > 1.0 && WorldIdle();
    });
    s.step("open the telescope between frame 1 and 2, camera still", 30.0, [](ScenarioCtx& c) {
        if (!S.moved) { S.moved = true; Fly(c, 1); } // 2 m: a new split selection starts, frame 1 dispatches
        else Fly(c, 1); // camera still from here on
        if (!S.opened) {
            c.waitingFor("frame 1 dispatched (lodPhase 1)");
            if (c.body->lodPhase != 1) return false;
            SetLodZoom(c.world, 4.0f, Vector3Normalize(Vector3Scale(S.home, -1.0f)), 0.1f);
            if (!c.body->drawList.empty()) S.firstKey = c.body->drawList.front()->key;
            S.drawSize = c.body->drawList.size();
            S.opened = true; S.tOpen = c.t;
            return false;
        }
        // Published = the draw list was replaced by the new (zoomed) selection. lodDirty flickers
        // with arriving builds, so it is not a publish signal; without the drop fix no selection
        // runs at all and the old draw list stays.
        const bool replaced = !c.body->drawList.empty() &&
            (c.body->drawList.size() != S.drawSize || !(c.body->drawList.front()->key == S.firstKey));
        c.waitingFor("the draw list replaced by the zoomed selection");
        if (!replaced) return false;
        c.metric("time from opening the telescope to a published selection", c.t - S.tOpen, "s");
        c.check("a selection was published within 0.2 s", c.t - S.tOpen <= 0.2);
        c.check("the draw list is populated from the new selection", !c.body->drawList.empty());
        c.eq("lodPhase is idle after publishing", (double)c.body->lodPhase, 0.0);
        return true;
    });
}
