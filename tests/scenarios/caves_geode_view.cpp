// caves/geode-view (#1474): a look inside a geode - the eye at the centre of the nearest geode (a gem formation of shape
// geode) to the start, lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT), turned to four sides and up once the terrain
// there is built. Checks that the centre is hollow and that the wall is lined with the formation's gem ore.
#include "scenario.h"
#include "oreveins.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
struct State { bool found = false; Vector3 at{}, up{}, e1{}, e2{}; float r = 0.0f; } S;
}

SCENARIO("caves/geode-view") {
    s.tags = { "caves", "gems" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 180.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest geode", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 hc = Vector3Scale(home, c.field->radius + c.field->elevation(home));
        const int c0[3] = { (int)floorf(hc.x / kVeinCell), (int)floorf(hc.y / kVeinCell), (int)floorf(hc.z / kVeinCell) };
        float best = 1e30f;
        constexpr int R = 16; // cells: ~1.5 km
        for (int z = -R; z <= R; ++z)
            for (int y = -R; y <= R; ++y)
                for (int x = -R; x <= R; ++x) {
                    const VeinDeposit d = c.field->gemFormationOf(c0[0] + x, c0[1] + y, c0[2] + z);
                    if (!d.exists || d.shape != VeinShape::Geode) continue;
                    const float depth = c.field->radius + c.field->elevation(Vector3Normalize(d.centre)) - Vector3Length(d.centre);
                    const float dist = Vector3Distance(d.centre, hc);
                    if (depth < 6.0f || dist >= best) continue;
                    best = dist; S.found = true; S.at = d.centre; S.r = d.size;
                }
        if (!c.check("a geode within 1.5 km of the start", S.found)) { c.fail("no geode"); return true; }
        S.up = Vector3Normalize(S.at);
        S.e1 = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.e2 = Vector3CrossProduct(S.up, S.e1);
        c.metric("geode radius (m)", S.r, "m");
        c.metric("geode depth under the surface (m)", c.field->radius + c.field->elevation(S.up) - Vector3Length(S.at), "m");
        c.metric("geode distance from the start (m)", best, "m");
        c.check("the centre is hollow", c.field->baseDensityLod(S.at, 0.25f) < ISO_LEVEL);
        // The lining: gem ore just behind the wall in most directions (the wall noise moves it; 26 rays, half at least).
        int rays = 0, lined = 0;
        for (int i = -1; i <= 1; ++i)
            for (int j = -1; j <= 1; ++j)
                for (int k = -1; k <= 1; ++k) {
                    if (!i && !j && !k) continue;
                    const Vector3 dir = Vector3Normalize({ (float)i, (float)j, (float)k });
                    ++rays;
                    for (float t = 0.5f * S.r; t < OreVeins_GeodeLining(S.r); t += 0.1f) {
                        const Vector3 p = Vector3Add(S.at, Vector3Scale(dir, t));
                        if (c.field->baseDensityLod(p, 0.25f) < ISO_LEVEL) continue; // still the hollow
                        const float depth = c.field->radius + c.field->elevation(Vector3Normalize(p)) - Vector3Length(p);
                        const int kind = c.field->oreKind(p, depth);
                        lined += kind >= 0;
                        break;
                    }
                }
        c.metric("rays meeting gem ore at the wall", (float)lined, "");
        c.check("the wall is lined with gem ore (>= half of 26 rays)", 2 * lined >= rays);
        return true;
    });
    s.step("built", 60.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.camera(S.at, Vector3Add(S.at, Vector3Scale(S.e1, 5.0f)), S.up);
        c.waitingFor("the geode's terrain built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    for (int k = 0; k < 5; ++k) {
        s.step("look " + std::to_string(k), 4.0, [k](ScenarioCtx& c) {
            if (!S.found) return true;
            if (k == 0 && c.t < 0.05) c.cue();
            const float a = 1.5707963f * k;
            const Vector3 dir = k == 4 ? S.up : Vector3Add(Vector3Scale(S.e1, cosf(a)), Vector3Scale(S.e2, sinf(a)));
            const Vector3 eye = Vector3Subtract(S.at, Vector3Scale(dir, 0.3f * S.r)); // back a little: more of the far wall
            c.camera(eye, Vector3Add(eye, Vector3Scale(dir, 5.0f)), k == 4 ? S.e1 : S.up);
            if (c.t > 1.5) c.grab("look" + std::to_string(k));
            return c.t > 2.0;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside a geode (#1474): for a person to judge"); return true; });
}
