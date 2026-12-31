#include "scenario.h"
#include "factorywater.h"
#include "fishing.h"
#include "s0world.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <string>

namespace {
struct State { Vector3 ditch{}; Vector3 water{}; bool poured = false; } S;

void Aim(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(S.ditch);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0.0f, 0.0f, 1.0f }));
    c.camera(Vector3Add(S.ditch, Vector3Add(Vector3Scale(up, 4.0f), Vector3Scale(side, -4.0f))), S.ditch, up);
}

// fishing.cpp WaterAlongView, sampled the same way: first IsUnderwater along the camera view, 0.8..14 m.
bool FindAlongView(ScenarioCtx& c, Vector3& outLocal) {
    const Vector3 dir = Vector3Normalize(Vector3Subtract(c.world.camera.target, c.world.camera.position));
    for (float s = 0.8f; s <= 14.0f; s += 0.25f) {
        const Vector3 q = Vector3Add(c.world.camera.position, Vector3Scale(dir, s));
        if (IsUnderwater(c.world, q)) { outLocal = c.body->toLocal(q); return true; }
    }
    return false;
}
} // namespace

SCENARIO("fish/s0-ditch") {
    s.tags = { "fish", "water", "world", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.step("a dug ditch, dry, S0 only", 120.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{}; Fishing_Reset();
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const float elev = c.field->elevation(d);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
        const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(d, c.field->radius + elev - 0.1f), Vector3Scale(side, 2.5f)));
        S.ditch = Vector3Scale(dd, c.field->radius + c.field->elevation(dd) - 0.2f);
        c.check("no sea or generated water by the ditch", elev >= 3.0f && !c.field->inlandWaterNear(d, 4.0f), std::to_string(elev));
        c.check("S0 only owns the planet's water", s0world::Owns(*c.body));
        TerrainEdit dig{ S.ditch, 1.4f, -1.0f, true };
        ApplyTerrainEdits(*c.body, &dig, 1, EditCause::Test);
        c.check("the ditch is dry before pouring", !IsUnderwaterAt(*c.body, S.ditch));
        Aim(c);
        return true;
    });
    s.step("poured S0 water along the view", 200.0, [](ScenarioCtx& c) {
        Aim(c);
        if (c.t < 3.0 || !WorldIdle()) return false;
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || w->view().now->tick < 40) return false;
        if (!S.poured) {
            const int64_t put = factorywater::Pour(*c.body, S.ditch, 3 * factorywater::kUmPerM3, 71);
            c.note("S0 pour accepted (um): " + std::to_string(put));
            if (put <= 0) return false;
            S.poured = true;
        }
        if (!FindAlongView(c, S.water)) return false;
        c.check("the view scan finds S0-only water", IsUnderwaterAt(*c.body, S.water));
        return true;
    });
    s.step("a cast at that water lands a fish", 60.0, [](ScenarioCtx& c) {
        const std::string got = Fishing_TestCast(c.world, *c.body, S.water, false);
        c.check("the cast lands a fish", !got.empty() && (got == "raw_trout" || got == "raw_catfish" || got == "raw_cod"), got);
        return true;
    });
    s.step("drained: no water along the view", 200.0, [](ScenarioCtx& c) {
        Aim(c);
        factorywater::Take(*c.body, S.ditch, 2.5f, 10 * factorywater::kUmPerM3, 72);
        Vector3 probe{};
        if (IsUnderwaterAt(*c.body, S.water) || FindAlongView(c, probe)) return false;
        c.check("the found point is dry", !IsUnderwaterAt(*c.body, S.water));
        c.check("the view scan finds nothing", !FindAlongView(c, probe));
        return true;
    });
}
