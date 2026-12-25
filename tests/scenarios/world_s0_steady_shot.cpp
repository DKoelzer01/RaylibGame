// Throwaway diagnostic (#4176, not for merge): the small river of world/s0-steady-small seen from its bank at eye height.
#include "scenario.h"
#include "rivers.h"
#include "s0source.h"
#include "s0surface.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>

namespace {

struct Spot {
    Vector3 up{}, along{}, side{}; // at the link's middle: up, downstream, across
    float width = 0.0f;
} P;

bool Find(ScenarioCtx& c) {
    const float R = c.field->radius;
    const Vector3 at = Vector3Scale(s0terrain::DirAt(0.0f, 0.0f, R), R);
    float best = 1e30f;
    c.field->rivers()->forEachLink([&](const RiverNetwork::Link& l) {
        const float w = 0.5f * (l.wa + l.wb);
        const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
        const float d = Vector3Distance(mid, at);
        if (l.inLake || w < 3.0f || w > 8.0f || d >= best) return;
        best = d;
        P.up = Vector3Normalize(mid);
        P.width = w;
        const Vector3 down = l.la >= l.lb ? Vector3Subtract(l.b, l.a) : Vector3Subtract(l.a, l.b);
        P.along = Vector3Normalize(Vector3Subtract(down, Vector3Scale(P.up, Vector3DotProduct(down, P.up))));
        P.side = Vector3Normalize(Vector3CrossProduct(P.up, P.along));
    });
    return best < 1e29f;
}

// body-local: `along` m downstream and `side` m across from the link's middle, z m over the ground there
Vector3 At(ScenarioCtx& c, float along, float side, float z) {
    const float R = c.field->radius;
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(P.up, R),
                                                  Vector3Add(Vector3Scale(P.along, along), Vector3Scale(P.side, side))));
    return Vector3Scale(d, R + c.field->elevation(d) + z);
}

// standing on the bank, looking along the river (way: 1 downstream, -1 upstream)
void Stand(ScenarioCtx& c, float way) {
    const float off = 0.5f * P.width + 1.5f;
    c.camera(At(c, -6.0f * way, off, 1.6f), At(c, 12.0f * way, 0.0f, 0.3f), P.up);
}

} // namespace

SCENARIO("world/s0-steady-shot") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 1500.0;
    s.needsRender = true;
    s.record = false;
    s.step("to the river", 60.0, [](ScenarioCtx& c) {
        if (!c.check("a small river", c.field->rivers() != nullptr && Find(c))) return true;
        Stand(c, 1.0f);
        if (c.t < 3.0) return false;
        s0world::SetMaker(s0world::PlanetMaker());
        return true;
    });
    s.step("the window is drawn", 1200.0, [](ScenarioCtx& c) {
        Stand(c, 1.0f);
        c.waitingForWall("the settled S0 window");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || w->view().now->tick < 40 || s0surface::Window().frames <= 20 || c.t < 20.0 || !WorldIdle()) return false;
        c.note(TextFormat("steady-shot: width %.1f m, window tick %lld, %ld frames", P.width, (long long)w->view().now->tick, s0surface::Window().frames));
        c.shot("steady_small_downstream", 100.0);
        return true;
    });
    s.step("upstream", 120.0, [](ScenarioCtx& c) {
        Stand(c, -1.0f);
        if (c.t < 8.0) return false;
        c.shot("steady_small_upstream", 100.0);
        return true;
    });
}
