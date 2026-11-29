// caves/crystal-view (#1474): a look inside a crystal cave - the eye 3 m over the centre of the nearest chamber in the
// crystal region (underground.h) to the start, lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT), turned to four sides
// and up once the terrain there is built. Checks: the wall is lined with gem ore, and giant crystals stand in the room.
#include "scenario.h"
#include "underground.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct State { bool found = false; Vector3 at{}, up{}, e1{}, e2{}; } S;
}

SCENARIO("caves/crystal-view") {
    s.tags = { "caves", "gems" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 240.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest crystal cave", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        std::vector<Vector3> chambers;
        c.field->caveMouthsList(home, 6000.0f, 3, chambers); // kind 3: chamber centres
        const Vector3 hc = Vector3Scale(home, c.field->radius);
        float best = 1e30f;
        for (const Vector3& ch : chambers) {
            if (Underground_RegionAt(*c.field, ch) != UndergroundRegion::Crystal) continue;
            const float d = Vector3Distance(ch, hc);
            if (d < best) { best = d; S.at = ch; S.found = true; }
        }
        c.metric("chambers within 6 km", (float)chambers.size(), "");
        if (!c.check("a crystal cave within 6 km of the start", S.found)) { c.fail("no crystal cave"); return true; }
        S.up = Vector3Normalize(S.at);
        S.e1 = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.e2 = Vector3CrossProduct(S.up, S.e1);
        c.metric("crystal cave distance from the start (m)", best, "m");
        c.metric("crystal cave depth under the surface (m)", c.field->radius + c.field->elevation(S.up) - Vector3Length(S.at), "m");
        // 32 level rays from 3 m over the centre: the first rock each meets. Lined: gem ore there. Early rock (inside 8 m,
        // the smallest chamber's half-width is 15 m): a crystal or a boulder standing in the room.
        const Vector3 eye = Vector3Add(S.at, Vector3Scale(S.up, 3.0f));
        if (!c.check("the centre is hollow", c.field->baseDensityLod(eye, 0.25f) < ISO_LEVEL)) return true;
        int lined = 0, early = 0;
        constexpr int kRays = 32;
        for (int i = 0; i < kRays; ++i) {
            const float a = 2.0f * PI * i / kRays;
            const Vector3 dir = Vector3Add(Vector3Scale(S.e1, cosf(a)), Vector3Scale(S.e2, sinf(a)));
            for (float t = 0.5f; t < 80.0f; t += 0.25f) {
                const Vector3 p = Vector3Add(eye, Vector3Scale(dir, t));
                if (c.field->baseDensityLod(p, 0.25f) < ISO_LEVEL) continue;
                const Vector3 q = Vector3Add(p, Vector3Scale(dir, 0.3f)); // just inside the rock
                const int kind = c.field->oreKind(q, c.field->radius + c.field->elevation(Vector3Normalize(q)) - Vector3Length(q));
                const char* item = kind >= 0 ? PlanetField::OreKindName(kind) : nullptr;
                lined += item && (std::string(item) == "quartz" || std::string(item) == "amethyst");
                early += t < 8.0f;
                break;
            }
        }
        c.metric("rays meeting quartz or amethyst", (float)lined, "");
        c.metric("rays meeting rock within 8 m (crystals, boulders)", (float)early, "");
        c.check("the walls are lined with gem ore (>= half of 32 rays)", 2 * lined >= kRays);
        return true;
    });
    s.step("built", 90.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        const Vector3 eye = Vector3Add(S.at, Vector3Scale(S.up, 3.0f));
        c.camera(eye, Vector3Add(eye, Vector3Scale(S.e1, 20.0f)), S.up);
        c.waitingFor("the cave's terrain built (an idle world)");
        return c.t > 2.0 && WorldIdle();
    });
    for (int k = 0; k < 5; ++k) {
        s.step("look " + std::to_string(k), 4.0, [k](ScenarioCtx& c) {
            if (!S.found) return true;
            if (k == 0 && c.t < 0.05) c.cue();
            const float a = 1.5707963f * k;
            const Vector3 eye = Vector3Add(S.at, Vector3Scale(S.up, 3.0f));
            const Vector3 dir = k == 4 ? S.up : Vector3Add(Vector3Add(Vector3Scale(S.e1, cosf(a)), Vector3Scale(S.e2, sinf(a))), Vector3Scale(S.up, 0.15f));
            c.camera(eye, Vector3Add(eye, Vector3Scale(dir, 20.0f)), k == 4 ? S.e1 : S.up);
            if (c.t > 1.5) c.grab("look" + std::to_string(k));
            return c.t > 2.0;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside a crystal cave (#1474): for a person to judge"); return true; });
}
