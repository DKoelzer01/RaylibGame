#include "scenario.h"
#include "factorywater.h"
#include "rivers.h"
#include "s0world.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>

namespace {

Vector3 gWet{};
bool gFound = false;

float GeneratedSurface(const PlanetField& f, Vector3 d) {
    float surface = f.seaLevelRadius();
    if (f.inlandWaterNear(d, 0.0f)) {
        const float w = f.waterElevation(d);
        if (w != PlanetField::kNoWater) surface = std::max(surface, f.seaLevelRadius() + w);
    }
    return surface > f.radius + f.elevation(d) ? surface : 0.0f;
}

bool FindRiver(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    const float R = f.radius;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 800.0f; r < 6000.0f; r += 10.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * k / 64.0f;
            const Vector3 out = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(out, r / R)));
            const float surface = GeneratedSurface(f, d), bed = R + f.elevation(d);
            if (surface <= 0.0f || surface - bed < 1.0f) continue;
            if (f.waterSourceAt(d).kind != 1 || net->nearest(d, 60.0f).depth < 1.0f) continue;
            gWet = Vector3Scale(d, std::max(surface - 0.3f, bed + 0.2f));
            return true;
        }
    return false;
}

} // namespace

SCENARIO("world/s0-far-current-drain") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 300.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { return c.T > 1.0 && WorldIdle(); });
    s.step("find a far river", 30.0, [](ScenarioCtx& c) {
        gFound = FindRiver(c);
        return c.check("far river found", gFound);
    });
    s.step("undrained current", 10.0, [](ScenarioCtx& c) {
        if (!gFound) return true;
        c.check("no window yet", s0world::NoWindow(*c.body, gWet));
        c.check("undrained current", Vector3Length(RiverCurrent(c.body, c.body->toWorld(gWet))) > 0.0f);
        return true;
    });
    s.step("drain the far reach", 30.0, [](ScenarioCtx& c) {
        if (!gFound) return true;
        bool dry = false;
        for (int i = 0; i < 30; ++i) {
            const int64_t got = factorywater::Take(*c.body, gWet, 2.5f, 10 * factorywater::kUmPerM3, 77);
            if (got <= 0) { dry = true; break; }
        }
        float surf, bed;
        c.check("drained (a take returned 0)", dry);
        c.check("FarLevel reports dry", s0world::FarLevel(*c.body, gWet, surf, bed) && std::isnan(surf));
        return true;
    });
    s.step("drained current is zero", 10.0, [](ScenarioCtx& c) {
        if (!gFound) return true;
        c.check("drained current", Vector3Length(RiverCurrent(c.body, c.body->toWorld(gWet))) < 0.01f);
        return true;
    });
}
