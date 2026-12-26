// diag/s0-sea-pic (#6493, temporary, never merge): in-game pictures over open sea whose S0 region box ends under sea level.
// S0DIAG_DIR="x y z" the spot; S0DIAG_SHOTS the folder.
#include "scenario.h"
#include "s0source.h"
#include "s0world.h"
#include "voxel.h"
#include "bodies.h"
#include "worldtypes.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace {
Vector3 Dir() {
    Vector3 d{ -0.783631f, -0.098695f, 0.613336f };
    if (const char* e = getenv("S0DIAG_DIR")) sscanf(e, "%f %f %f", &d.x, &d.y, &d.z);
    return Vector3Normalize(d);
}
// eye `up` m over the sea, looking `ahead` m on and `down` m under the sea
void Aim(ScenarioCtx& c, float up, float ahead, float down) {
    const float R = c.field->radius;
    const Vector3 d = Dir(), side = Vector3Normalize(Vector3CrossProduct(d, Vector3{ 0, 1, 0 }));
    const Vector3 eye = Vector3Scale(d, R + up);
    const Vector3 to = Vector3Scale(Vector3Normalize(Vector3Add(d, Vector3Scale(side, ahead / R))), R - down);
    c.camera(eye, to, d);
}
void Say(ScenarioCtx& c, const char* at) {
    const float R = c.field->radius;
    const s0source::Region r = s0source::FitRegion(*c.field, Dir(), 1024, 1024);
    for (const float depth : { 1.0f, 3.0f, 20.0f, 60.0f }) {
        const Vector3 q = Vector3Scale(Dir(), R - depth);
        s0spot::Sample s;
        const bool ok = s0world::Query(*c.body, q, s);
        printf("PIC %s: %.0f m under sea level: window answers %d, underwater %d, surface %.2f m over floor %.0f; box top %.0f m, gap %d; fluid under %d\n", at, depth, (int)ok,
               ok ? (int)s.underwater : -1, ok ? s.surfM : 0.0f, r.floorM, r.floorM + (float)r.layers, (int)s0world::GapAt(*c.body, q),
               (int)IsUnderwaterAt(*c.body, q));
    }
    fflush(stdout);
}
} // namespace

SCENARIO("diag/s0-sea-pic") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    s.step("above", 300.0, [](ScenarioCtx& c) {
        Aim(c, 25.0f, 90.0f, 0.0f);
        if (c.t < 40.0) return false;
        Say(c, "above");
        c.grab("above");
        return true;
    });
    s.step("higher", 300.0, [](ScenarioCtx& c) {
        Aim(c, 90.0f, 150.0f, 0.0f);
        if (c.t < 15.0) return false;
        c.grab("higher");
        return true;
    });
    s.step("under", 300.0, [](ScenarioCtx& c) {
        Aim(c, -3.0f, 60.0f, 8.0f);
        if (c.t < 15.0) return false;
        Say(c, "under");
        c.grab("under");
        return true;
    });
}
