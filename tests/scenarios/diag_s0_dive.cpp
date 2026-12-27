// diag/s0-dive (#6503, temporary, never merge): the game's own view, swimming 6 m under an open-sea spot by day.
// S0DIAG_DIR="x y z" the spot.
#include "scenario.h"
#include "s0world.h"
#include "voxel.h"
#include "bodies.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>
#include <cstdlib>

namespace {
Vector3 Dir() {
    Vector3 d{ 0, 1, 0 };
    if (const char* e = getenv("S0DIAG_DIR")) sscanf(e, "%f %f %f", &d.x, &d.y, &d.z);
    return Vector3Normalize(d);
}
void Dive(ScenarioCtx& c, float depth, float rise) {
    const float R = c.field->radius;
    const Vector3 d = Dir(), side = Vector3Normalize(Vector3CrossProduct(d, Vector3{ 0, 1, 0 }));
    const Vector3 eye = Vector3Scale(d, R - depth);
    gScenarioCamera = false;
    c.camera(eye, Vector3Add(eye, Vector3Add(Vector3Scale(side, 10.0f), Vector3Scale(d, rise))), d);
}
void Say(ScenarioCtx& c, const char* at) {
    const float R = c.field->radius;
    s0spot::Sample s;
    const Vector3 q = Vector3Scale(Dir(), R - 4.0f);
    const bool ok = s0world::Query(*c.body, q, s);
    printf("PIC %s: window answers %d, underwater %d, game underwater %d\n", at, (int)ok, ok ? (int)s.underwater : -1, (int)IsUnderwaterAt(*c.body, q));
    fflush(stdout);
}
} // namespace

SCENARIO("diag/s0-dive") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 800.0;
    s.record = false;
    s.needsRender = true;
    s.step("under", 300.0, [](ScenarioCtx& c) {
        Dive(c, 5.0f, getenv("S0DIAG_RISE") ? (float)atof(getenv("S0DIAG_RISE")) : -1.3f);
        if (c.t < 45.0) return false;
        Say(c, "under");
        c.grab("under");
        return true;
    });
}
