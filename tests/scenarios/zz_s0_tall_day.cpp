// diag only (#6427): the region made at a high point, then a temperate river that lay under the box floor as it was: the query's
// height, and pictures by day from the bank.
#include "scenario.h"
#include "s0world.h"
#include "s0spot.h"
#include "s0source.h"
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
Vector3 kAnchor{}, kRiver{}; // found in this world's own field (the first step)
bool gFound = false;
bool Search(ScenarioCtx& c) {
    const RiverNetwork& net = *c.field->rivers();
    const RiverNetwork::NaturalScope natural;
    for (int n = 0; n < 6000; ++n) {
        const float y = 1.0f - ((float)n + 0.5f) / 3000.0f, r = std::sqrt(1.0f - y * y), turn = 2.399963f * (float)n;
        const Vector3 dir = Vector3Normalize(Vector3{ r * std::cos(turn), y, r * std::sin(turn) });
        if (std::fabs(y) > 0.65f || c.field->elevation(dir, 0.0f) < 150.0f) continue;
        const s0source::Region fit = s0source::FitRegion(*c.field, dir, s0world::kPlanetRegion, s0world::kPlanetRegion);
        if (fit.reliefM < 300.0f) continue;
        // the floor before this PR (256 layers)
        const float lo = fit.floorM + 24.0f, hi = lo + fit.reliefM;
        float old = std::max(std::floor(lo - 24.0f), std::min(std::ceil(hi + 24.0f - 256.0f), std::floor(lo - 8.0f)));
        if (hi + 24.0f - old > 256.0f) old = std::max(old, std::floor(c.field->elevation(fit.frame.up, 0.0f) - 96.0f));
        for (int j = 128; j < fit.ny - 128; j += 24)
            for (int i = 128; i < fit.nx - 128; i += 24) {
                const Vector3 d = s0source::ColumnDir(fit, i, j, c.field->radius);
                const RiverNetwork::Hit h = net.nearest(d, 60.0f);
                if (!h.found || h.dist > h.halfWidth || h.halfWidth < 3.0f || h.slope > 0.02f) continue;
                const float g = c.field->elevation(d, 0.0f);
                float lv = 0, out = 0;
                if (g < 3.0f || g > old - 10.0f || (net.lakeAt(d, lv, out) && out < 60.0f)) continue;
                const auto cl = c.field->climateAt(d, g);
                if (cl.temp < 8.0f || cl.temp > 22.0f || cl.moist < 0.3f) continue;
                Vector3 p = d; // 120 m along it both ways: still a river, little bend
                int k = 0;
                for (; k < 24; ++k) {
                    if (k == 12) p = d;
                    const RiverNetwork::Hit a = net.nearest(p, 60.0f);
                    if (!a.found || a.dist > a.halfWidth + 6.0f || a.slope > 0.03f || Vector3DotProduct(a.down, h.down) < 0.8f) break;
                    p = Vector3Normalize(Vector3Add(p, Vector3Scale(a.down, (k < 12 ? 10.0f : -10.0f) / c.field->radius)));
                }
                if (k < 24) continue;
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(h.down, d));
                Vector3 mid = d;
                float best = h.dist;
                for (float m = -h.halfWidth; m <= h.halfWidth; m += 0.5f) {
                    const Vector3 q = Vector3Normalize(Vector3Add(d, Vector3Scale(side, m / c.field->radius)));
                    const RiverNetwork::Hit a = net.nearest(q, 60.0f);
                    if (a.found && a.dist < best) best = a.dist, mid = q;
                }
                kAnchor = dir;
                kRiver = mid;
                c.note(TextFormat("river %.6f %.6f %.6f anchor %.6f %.6f %.6f: ground %.1f, temp %.1f C, moist %.2f, old floor %.0f (%.0f m over the ground), new floor %.0f",
                                  mid.x, mid.y, mid.z, dir.x, dir.y, dir.z, g, cl.temp, cl.moist, old, old - g, fit.floorM));
                return true;
            }
    }
    return false;
}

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
        if (c.frame < 2) gFound = false;
        if (!gFound) gFound = Search(c);
        if (!gFound) { c.check("a temperate river under the old floor", false, "none"); return true; }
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
