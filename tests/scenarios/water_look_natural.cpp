// water/look-lake and water/look-river (#6036 experiment, not for merge): the water-look matrix on the nearest baked lake
// and river of seed 42.
#include "water_foam_matrix.h"
#include "rivers.h"
#include <algorithm>
#include <memory>

namespace {
void Natural(ScenarioDef& s, bool river) {
    s.tags = { "scratch", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud", "--window", "1280", "720", "--native-window" };
    s.timeout = 850.0;
    s.record = false;
    s.needsRender = true;
    auto m = std::make_shared<foam::Matrix>();
    m->s0 = false;
    m->scene = river ? "river" : "lake";
    s.step("find the water", 60.0, [m, river](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!net) { c.fail("no rivers"); return true; }
        const float R = f.radius;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        auto at = [&](Vector3 dir, float alt) { return Vector3Scale(dir, R + alt); };
        auto move = [&](Vector3 dir, Vector3 t, float metres) { return Vector3Normalize(Vector3Add(Vector3Scale(dir, R), Vector3Scale(t, metres))); };
        auto floorAt = [&](Vector3 d) { const float h = f.elevation(d, 0.0f), w = f.waterElevation(d, 0.0f); return w != PlanetField::kNoWater ? std::max(h, w) : h; };
        Vector3 mid{}, side{}, along{};
        float level = 0.0f, half = 8.0f, best = 1e30f;
        if (river) {
            net->forEachLink([&](const RiverNetwork::Link& l) {
                if (l.inLake) return;
                const Vector3 a = Vector3Normalize(l.a), b = Vector3Normalize(l.b), d = Vector3Normalize(Vector3Lerp(a, b, 0.5f));
                const float dist = Vector3Distance(d, home);
                if (dist >= best) return;
                const RiverNetwork::Hit h = net->nearest(d, 60.0f);
                const float w = f.waterElevation(d, 0.0f);
                if (!h.found || h.halfWidth < 4.0f || h.halfWidth > 25.0f || w == PlanetField::kNoWater || w - f.elevation(d, 0.0f) < 0.6f) return;
                best = dist; mid = d; level = w; half = h.halfWidth;
                along = Vector3Normalize(Vector3Subtract(b, a));
                side = Vector3Normalize(Vector3CrossProduct(d, along));
            });
        } else {
            for (int i = 0; i < 128; ++i)
                for (int j = 0; j < 64; ++j) {
                    const float lat = (j + 0.5f) / 64.0f * PI - PI / 2.0f, lon = (i + 0.5f) / 128.0f * 2.0f * PI - PI;
                    float lv, lo; int id = -1;
                    if (!net->lakeAt({ cosf(lat) * cosf(lon), sinf(lat), cosf(lat) * sinf(lon) }, lv, lo, id) || id < 0) continue;
                    const RiverNetwork::LakeInfo li = net->lakeInfo(id);
                    const float dist = Vector3Distance(li.dir, home);
                    if (dist >= best || li.r < 40.0f || f.waterElevation(li.dir, 0.0f) - f.elevation(li.dir, 0.0f) < 1.0f) continue;
                    best = dist; mid = li.dir; level = f.waterElevation(li.dir, 0.0f);
                }
        }
        if (best > 1e29f) { c.fail("none found"); return true; }
        if (!river) { // walk out from the middle to the shore
            const Vector3 t = Vector3Normalize(Vector3CrossProduct(mid, Vector3{ 0, 1, 0 }));
            Vector3 shore = mid;
            for (float d = 2.0f; d < 1500.0f; d += 2.0f) {
                const Vector3 q = move(mid, t, d);
                if (f.elevation(q, 0.0f) > level - 0.05f) { shore = q; break; }
                shore = q;
            }
            mid = shore; side = t;
            along = Vector3Normalize(Vector3CrossProduct(mid, t));
        }
        const Vector3 up = mid;
        if (river) {
            const Vector3 e = move(mid, side, half + 1.0f), look = move(move(mid, along, 12.0f), side, -0.2f * half);
            m->cams.push_back({ "eye", at(e, floorAt(e) + 1.7f), at(look, level), up });
            const Vector3 a = move(move(mid, side, half + 4.0f), along, -12.0f);
            m->cams.push_back({ "above", at(a, floorAt(a) + 20.0f), at(move(mid, along, 4.0f), level), up });
        } else {
            const Vector3 e = move(mid, side, 1.5f), look = move(mid, side, -14.0f);
            m->cams.push_back({ "eye", at(e, floorAt(e) + 1.7f), at(look, level), up });
            const Vector3 a = move(mid, side, 6.0f);
            m->cams.push_back({ "above", at(a, floorAt(a) + 22.0f), at(move(mid, side, -18.0f), level), up });
            // (#6387) low and close, looking along the shore over the uneven dry ground
            const Vector3 g = move(move(mid, along, -5.0f), side, 0.3f), gl = move(mid, along, 3.0f);
            m->cams.push_back({ "edge", at(g, floorAt(g) + 0.8f), at(gl, level), up });
        }
        char t[200];
        snprintf(t, sizeof t, "%s found: level %.2f, half width %.1f m", river ? "river" : "lake", level, half);
        c.note(t);
        return true;
    });
    s.step("pictures", 800.0, [m](ScenarioCtx& c) { return foam::Step(c, *m); });
}
}
SCENARIO("water/look-lake") { Natural(s, false); }
SCENARIO("water/look-river") { Natural(s, true); }
