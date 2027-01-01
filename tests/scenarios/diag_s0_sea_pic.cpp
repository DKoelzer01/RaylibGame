// diag (#6865, never merge): one river mouth (seed 42, m75) two minutes of S0 game time after the window goes live.
#include "scenario.h"
#include "rivers.h"
#include "s0world.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>
#include <cstdlib>

namespace {
int gStart = -1;
void Look(ScenarioCtx& c) {
    const Vector3 m = Vector3Normalize({ -0.000414f, -0.779696f, 0.626158f });
    const float R = c.field->radius;
    const RiverNetwork::Hit h = c.field->rivers()->nearest(m, 60.0f);
    const Vector3 down = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(m, Vector3DotProduct(h.down, m))));
    auto at = [&](float downM, float up) { return Vector3Scale(Vector3Normalize(Vector3Add(m, Vector3Scale(down, downM / R))), R + up); };
    const float eyeD = getenv("PIC_D") ? (float)atof(getenv("PIC_D")) : 25.0f, eyeH = getenv("PIC_H") ? (float)atof(getenv("PIC_H")) : 35.0f;
    c.camera(at(eyeD, eyeH), at(-35.0f, 1.0f), m);
}
} // namespace

SCENARIO("diag/s0-sea-pic") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 3000.0;
    s.needsRender = true;
    s.record = false;
    s.step("s0 on", 120.0, [](ScenarioCtx& c) {
        gStart = -1;
        if (!WorldIdle() || c.t < 1.0) return false;
        s0world::StartWorldSetting(false, true);
        Look(c);
        return c.check("S0 enabled", s0world::Enabled());
    });
    s.step("window and two minutes", 2800.0, [](ScenarioCtx& c) {
        Look(c);
        const s0world::World* w = s0world::Active();
        c.waitingForWall("the S0 window");
        if (!w || !w->view().now) return false;
        if (gStart < 0) gStart = (int)w->view().now->tick;
        if ((int)w->view().now->tick < gStart + 4800) return false;
        const s0sites::Site* site = w->site();
        if (site) printf("PIC: ticks %d..%d, inflow %.3f m3/s in %zu sources, origin %d %d\n", gStart, (int)w->view().now->tick, site->sourceRateMm3s() * 1e-9,
                         site->sources().size(), site->originX(), site->originY());
        c.shot("mouth");
        return true;
    });
}
