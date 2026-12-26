// diag only (#6427): the region made at a high point, then a temperate river that lay under the box floor as it was: the query's
// height, and pictures by day from the bank.
#include "scenario.h"
#include "s0world.h"
#include "s0spot.h"
#include "rivers.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {

double gStart = 0;
const Vector3 kAnchor{ -0.837322f, 0.475833f, 0.269212f }, kRiver{ -0.840824f, 0.471609f, 0.265708f };

Vector3 At(ScenarioCtx& c, Vector3 dir, float alt) { return Vector3Scale(Vector3Normalize(dir), c.field->radius + alt); }
Vector3 Off(ScenarioCtx& c, Vector3 dir, Vector3 t, float m) { return Vector3Normalize(Vector3Add(dir, Vector3Scale(t, m / c.field->radius))); }

struct Reach { Vector3 mid, down, side, bank; float level, half, back; };
Reach Find(ScenarioCtx& c) {
    const RiverNetwork::NaturalScope natural;
    const RiverNetwork::Hit h = c.field->rivers()->nearest(Vector3Normalize(kRiver), 60.0f);
    Reach r{};
    r.mid = Vector3Normalize(kRiver);
    r.down = h.down;
    r.side = Vector3Normalize(Vector3CrossProduct(h.down, r.mid));
    r.level = h.level;
    r.half = h.halfWidth;
    // the nearest dry bank to either side
    for (float m = h.halfWidth; m < 60.0f; m += 1.0f)
        for (const float s : { 1.0f, -1.0f }) {
            const Vector3 p = Off(c, r.mid, r.side, s * m);
            if (c.field->elevation(p) > h.level + 0.3f) { r.bank = p; r.back = s * m; return r; }
        }
    r.bank = Off(c, r.mid, r.side, h.halfWidth + 8.0f);
    r.back = h.halfWidth + 8.0f;
    return r;
}
// along the channel's centre, m metres down (negative: up)
Vector3 Along(ScenarioCtx& c, Vector3 from, float m) {
    const RiverNetwork::NaturalScope natural;
    Vector3 p = from;
    for (float d = 0; d < std::fabs(m); d += 5.0f) {
        const RiverNetwork::Hit h = c.field->rivers()->nearest(p, 60.0f);
        p = Off(c, p, h.down, m > 0 ? 5.0f : -5.0f);
    }
    return p;
}

void Sun(ScenarioCtx& c, Vector3 up, Vector3 ahead) {
    const Vector3 side = Vector3CrossProduct(ahead, up);
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(up, 0.7f), Vector3Add(Vector3Scale(ahead, 0.4f), Vector3Scale(side, -0.5f)))));
}

void View(ScenarioDef& s, const char* name, float alongM, float eyeUp) {
    s.step(name, 600.0, [name, alongM, eyeUp](ScenarioCtx& c) {
        if (c.frame < 2) gStart = c.t;
        Weather_Force((int)WeatherKind::Clear);
        const Reach r = Find(c);
        const float bankH = std::max(c.field->elevation(r.bank), r.level);
        const Vector3 eye = At(c, r.bank, bankH + eyeUp);
        c.camera(eye, At(c, Along(c, r.mid, alongM), r.level), r.bank);
        Sun(c, r.bank, Vector3Normalize(Vector3Scale(r.down, alongM)));
        c.waitingFor("the view");
        if (c.t - gStart < 20.0 || !WorldIdle()) return false;
        c.shot(name, 100.0);
        Image img = LoadImageFromScreen();
        ExportImage(img, TextFormat("zz_tall_%s.png", name));
        UnloadImage(img);
        return true;
    });
}

} // namespace

SCENARIO("world/zz-s0-tall-day") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 7;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 1500.0;
    s.needsRender = true;
    s.record = false;
    s.step("the region at the high point", 600.0, [](ScenarioCtx& c) {
        const Vector3 a = Vector3Normalize(kAnchor);
        const float g = c.field->elevation(a);
        c.camera(At(c, a, g + 30.0f), At(c, kRiver, c.field->elevation(Vector3Normalize(kRiver))), a);
        c.waitingFor("the first window");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || c.t < 3.0) return false;
        const s0world::View v = w->view();
        c.note(TextFormat("anchor ground %.1f m, floor %.1f m, layers %d", g, v.floorRadius - c.field->radius, v.layers));
        return true;
    });
    s.step("the query at the river", 900.0, [](ScenarioCtx& c) {
        if (c.frame < 2) gStart = -1;
        Weather_Force((int)WeatherKind::Clear);
        const Reach r = Find(c);
        c.camera(At(c, r.bank, c.field->elevation(r.bank) + 1.7f), At(c, Along(c, r.mid, 40.0f), r.level), r.bank);
        Sun(c, r.bank, r.down);
        c.waitingFor("the window at the river");
        const s0world::World* w = s0world::Active();
        s0spot::Sample q;
        const float bed = c.field->elevation(r.mid);
        if (!w || !w->view().now || !s0world::Query(*c.body, At(c, r.mid, bed + 0.2f), q)) return false;
        if (gStart < 0) gStart = c.t;
        if (c.t - gStart < 30.0 || !WorldIdle()) return false;
        const s0world::View v = w->view();
        const float floorM = v.floorRadius - c.field->radius;
        const float surf = floorM + q.surfM;
        c.note(TextFormat("floor %.1f m, layers %d, half width %.1f m, eye bank %.0f m from the middle", floorM, v.layers, r.half, r.back));
        c.note(TextFormat("QUERY middle: surface %.2f m, bed %.2f m, depth %.2f m; generated level %.2f, ground %.2f", surf, floorM + q.bedM, q.surfM - q.bedM, r.level, bed));
        c.check("water stands in the bed", q.surfM - q.bedM > 0.05f, TextFormat("%.3f m", q.surfM - q.bedM));
        c.check("the surface is near the generated one", std::fabs(surf - r.level) < 1.0f, TextFormat("%.2f vs %.2f", surf, r.level));
        for (const float along : { -60.0f, 0.0f, 60.0f, 120.0f }) {
            const Vector3 m = Along(c, r.mid, along);
            std::string line = TextFormat("CROSS %+.0f m (offset:ground/depth):", along);
            for (float x = -40.0f; x <= 40.0f; x += 4.0f) {
                const Vector3 p = Off(c, m, r.side, x);
                const float g = c.field->elevation(p);
                s0spot::Sample a;
                if (!s0world::Query(*c.body, At(c, p, g + 0.2f), a)) line += TextFormat(" %+.0f:%.1f/none", x, g);
                else line += TextFormat(" %+.0f:%.1f/%.2f@%.1f", x, g, std::max(0.0f, a.surfM - a.bedM), floorM + a.surfM);
            }
            c.note(line);
        }
        return true;
    });
    View(s, "day_down", 60.0f, 1.7f);
    View(s, "day_up", -60.0f, 1.7f);
    View(s, "day_high", 90.0f, 14.0f);
}
