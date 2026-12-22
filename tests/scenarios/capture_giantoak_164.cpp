// Capture only (PR #5351, #164), not for merging: the "before" of capture/giantoak-164 on staging. The same six views of the
// spot where that branch builds its Giant oak (seed 42), with world sites switched off: run with --record NAME
// --record-on-cue --record-every 30 --frames 6.
#include "scenario.h"
#include "player.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr long kHold = 30; // sim frames per view (= --record-every)
constexpr int kViews = 6;
const Vector3 kSpot{ 13361.75f, -32776.33f, -48964.46f }; // the site on capture/giantoak-164
double readyAt = -1.0, firstAt = -1.0;
long cueFrame = -1;

void View(ScenarioCtx& c, int i) {
    const Vector3 p = kSpot, up = Vector3Normalize(p);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    const Vector3 side = i < 3 ? t1 : t2;
    const float out[3] = { 24.0f, 40.0f, 150.0f }, high[3] = { 8.0f, 14.0f, 40.0f }, look[3] = { 9.0f, 10.0f, 8.0f };
    const int k = i % 3;
    const Vector3 d = Vector3Normalize(Vector3Add(p, Vector3Scale(side, out[k])));
    const float ground = fmaxf(Vector3Length(p), c.field->radius + c.field->elevation(d)); // (never under a rise)
    c.camera(Vector3Scale(d, ground + high[k]), Vector3Add(p, Vector3Scale(up, look[k])), up);
}
}

SCENARIO("capture/giantoak") {
    s.tags = { "capture" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.record = false; // (the capture job's own --record)
    s.needsRender = true;
    s.step("stand by the spot", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0 || !player.nearest) return false;
        Structures_SetEnabled(false);
        const Vector3 p = Vector3Normalize(kSpot);
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p, Vector3{ 0, 1, 0 }));
        const Vector3 d = Vector3Normalize(Vector3Add(p, Vector3Scale(t1, 60.0f / c.field->radius)));
        player.flyMode = false;
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f)));
        return true;
    });
    s.step("six views, one recorded frame each", 500.0, [](ScenarioCtx& c) {
        if (cueFrame < 0) {
            View(c, 0);
            if (firstAt < 0.0) firstAt = c.T;
            if (readyAt < 0.0 || !WorldIdle()) readyAt = c.T;
            // The world may never stay idle for 3 s (jobs 1157/1158): after 60 s the view is taken as it is.
            if (c.T - readyAt < 3.0 && c.T - firstAt < 60.0) { c.waitingFor("the view to settle"); return false; }
            cueFrame = c.frame;
            c.cue();
            return false;
        }
        const long n = c.frame - cueFrame;
        const int i = (int)((n + kHold / 2) / kHold); // view i around recorded frame i (rendered i * kHold)
        if (i >= kViews) {
            if (n < kViews * kHold) return false;
            c.check("six views taken", true);
            return true;
        }
        View(c, i);
        return false;
    });
}
