// diag only (#6427): the region made at a high point, then a river and a lake under the old box floor: surface, pour, intake, a picture.
#include "scenario.h"
#include "s0world.h"
#include "s0spot.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {

struct State { int phase = 0; double t0 = 0; int64_t took = 0; int64_t poured = 0; } S;

struct Spot { Vector3 anchor, dir; };
const Spot kRiver{ { -0.142707f, 0.983731f, 0.109129f }, { -0.137848f, 0.985191f, 0.101962f } };
const Spot kLake{ { 0.192048f, 0.978504f, 0.075149f }, { 0.201855f, 0.976708f, 0.072768f } };

Vector3 At(ScenarioCtx& c, Vector3 dir, float alt) { return Vector3Scale(Vector3Normalize(dir), c.field->radius + alt); }

void Define(ScenarioDef& s, const char* name, Spot spot) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 7;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 1500.0;
    s.needsRender = true;
    s.record = false;
    const std::string n = name;
    s.step("the region at the high point", 600.0, [spot](ScenarioCtx& c) {
        if (c.frame < 2) S = State{};
        const Vector3 a = Vector3Normalize(spot.anchor);
        const float g = c.field->elevation(a);
        c.camera(At(c, a, g + 30.0f), At(c, spot.dir, c.field->elevation(spot.dir)), a);
        c.waitingFor("the first window");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || c.t < 3.0) return false;
        const s0world::View v = w->view();
        c.note(TextFormat("anchor ground %.1f m, floor %.1f m, layers %d", g, v.floorRadius - c.field->radius, v.layers));
        return true;
    });
    s.step("at the water", 900.0, [spot, n](ScenarioCtx& c) {
        const Vector3 d = Vector3Normalize(spot.dir);
        const float ground = c.field->elevation(d), level = c.field->waterElevation(d, 0.0f);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
        const float back = n == "lake" ? 30.0f : 9.0f, up = n == "lake" ? 18.0f : 7.0f;
        const Vector3 eye = Vector3Add(At(c, d, std::max(level, ground) + up), Vector3Scale(side, back));
        c.camera(eye, At(c, d, ground), d);
        c.waitingFor("the window at the water");
        const s0world::World* w = s0world::Active();
        s0spot::Sample q;
        const bool ok = s0world::Query(*c.body, At(c, d, ground + 0.2f), q);
        if (!ok || !w || !w->view().now) return false;
        if (S.t0 == 0) S.t0 = c.t;
        if (c.t - S.t0 < 20.0 || !WorldIdle()) return false;
        const s0world::View v = w->view();
        const float floorM = v.floorRadius - c.field->radius;
        c.note(TextFormat("floor %.1f m, layers %d, ground %.2f, generated water level %.2f", floorM, v.layers, ground, level));
        c.note(TextFormat("query: surf %.2f m, bed %.2f m (absolute), underwater at ground+0.2 %d", floorM + q.surfM, floorM + q.bedM, (int)q.underwater));
        c.check("water stands at the ground", q.surfM - q.bedM > 0.05f, TextFormat("%.3f m", q.surfM - q.bedM));
        c.check("the surface is near the generated one", std::fabs(floorM + q.surfM - level) < 1.0f, TextFormat("%.2f vs %.2f", floorM + q.surfM, level));
        c.shot(n + "_before", 100.0);
        S.poured = s0world::Pour(*c.body, At(c, d, ground + 0.5f), s0spot::kUmPerM3, 1);
        c.check("a pour of 1 m3 is taken", S.poured == s0spot::kUmPerM3, std::to_string(S.poured));
        S.t0 = c.t;
        return true;
    });
    s.step("intake", 120.0, [spot, n](ScenarioCtx& c) {
        const Vector3 d = Vector3Normalize(spot.dir);
        const float ground = c.field->elevation(d);
        if (S.took <= 0) S.took = s0world::Take(*c.body, At(c, d, ground + 0.3f), 2.5f, s0spot::kUmPerM3 / 2, 2);
        if (S.took <= 0 && c.t < 60.0) return false;
        c.check("an intake gets water", S.took > 0, std::to_string(S.took));
        if (c.t < 5.0) return false;
        c.shot(n, 100.0);
        return true;
    });
}

} // namespace

SCENARIO("world/zz-s0-tall-river") { Define(s, "river", kRiver); }
SCENARIO("world/zz-s0-tall-lake") { Define(s, "lake", kLake); }
