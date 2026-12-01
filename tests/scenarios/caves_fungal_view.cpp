// caves/fungal-view (#1471): a look inside a fungal cave - the nearest cave passage to the start that lies in the Fungal
// underground region (underground.h): the eye on its axis, lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT), turned
// along the passage both ways, to a wall and down once the terrain there is built. Check: the ground the rays from the
// eye meet carries the fungal mat on a third of it or more. The pictures are kept for a person to judge.
#include "depthtable.h"
#include "scenario.h"
#include "underground.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace {
struct State { bool found = false; Vector3 at{}, up{}, ax{}, e1{}, e2{}; } S; // ax: along the passage; e1: ax made level
}

SCENARIO("caves/fungal-view") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest fungal cave", 30.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        auto depth = [&](Vector3 p) { return f.radius + f.elevation(Vector3Normalize(p)) - Vector3Length(p); };
        // Fungal ground over the planet: 4000 evenly spread directions (~3.4 km apart), 60 m down, nearest the start first.
        constexpr int kDirs = 4000;
        std::vector<std::pair<float, Vector3>> fungal; // distance from the start along the ground, the point 60 m down
        for (int i = 0; i < kDirs; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / kDirs, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            const float e = f.elevation(d);
            if (e < 5.0f) continue;
            const Vector3 p = Vector3Scale(d, f.radius + e - 60.0f);
            if (Underground_RegionAt(f, p) == UndergroundRegion::Fungal) fungal.push_back({ f.radius * Vector3Distance(d, home), p });
        }
        std::sort(fungal.begin(), fungal.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        c.metric("fungal ground (share of 4000 directions)", (float)fungal.size() / kDirs, "");
        // The nearest roomy passage there: 35-230 m down, its middle in the Fungal region.
        std::vector<PlanetField::CaveSpan> spans;
        for (size_t k = 0; k < fungal.size() && k < 40 && !S.found; ++k) {
            const Vector3 p = fungal[k].second;
            f.caveSpansNear(Vector3SubtractValue(p, 250.0f), Vector3AddValue(p, 250.0f), spans);
            float best = 1e30f;
            for (const auto& sp : spans) {
                const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
                const float dm = depth(m);
                if (sp.kind != 0 || std::min(sp.ra, sp.rb) < 2.5f || dm < kDepth.fungalMin + 5.0f || dm > kDepth.fungalMax - 20.0f) continue;
                if (Underground_RegionAt(f, m) != UndergroundRegion::Fungal || f.baseDensity(m) >= ISO_LEVEL) continue;
                if (Vector3Distance(m, p) < best) {
                    best = Vector3Distance(m, p); S.at = m; S.found = true;
                    S.e1 = Vector3Normalize(Vector3Subtract(sp.b, sp.a));
                }
            }
            if (S.found) c.metric("fungal cave distance from the start (m)", fungal[k].first, "m");
        }
        if (!c.check("a passage in the Fungal region", S.found)) { c.fail("no fungal cave"); return true; }
        S.up = Vector3Normalize(S.at);
        S.ax = S.e1;
        S.e1 = Vector3Normalize(Vector3Subtract(S.e1, Vector3Scale(S.up, Vector3DotProduct(S.e1, S.up)))); // level, along the passage
        S.e2 = Vector3CrossProduct(S.up, S.e1);
        c.metric("fungal cave depth under the surface (m)", depth(S.at), "m");
        // 48 rays from the eye, level and 45 degrees down: the material of the first ground each meets (as a mesh vertex
        // there reads it: at the cave's surface).
        int hit = 0, mat = 0;
        for (int i = 0; i < 48; ++i) {
            const float a = 2.0f * PI * (i % 24) / 24.0f;
            Vector3 dir = Vector3Add(Vector3Scale(S.e1, cosf(a)), Vector3Scale(S.e2, sinf(a)));
            if (i >= 24) dir = Vector3Normalize(Vector3Subtract(dir, S.up));
            for (float t = 0.25f; t < 60.0f; t += 0.1f) {
                const Vector3 p = Vector3Add(S.at, Vector3Scale(dir, t));
                const float base = f.baseDensity(p);
                if (base < ISO_LEVEL) continue;
                ++hit;
                mat += f.material(p, base) == VoxelMaterial::Mycelium;
                break;
            }
        }
        c.metric("rays meeting ground", (float)hit, "");
        c.metric("rays meeting the fungal mat", (float)mat, "");
        c.check("the fungal mat covers a third or more of the ground the rays meet", hit >= 24 && 3 * mat >= hit, std::to_string(mat) + " of " + std::to_string(hit));
        return true;
    });
    s.step("built", 240.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.camera(S.at, Vector3Add(S.at, Vector3Scale(S.ax, 20.0f)), S.up);
        c.waitingFor("the cave's terrain built (an idle world)");
        return c.t > 3.0 && WorldIdle();
    });
    for (int k = 0; k < 4; ++k) {
        s.step("look " + std::to_string(k), 4.0, [k](ScenarioCtx& c) {
            if (!S.found) return true;
            if (k == 0 && c.t < 0.05) c.cue();
            // Along the passage, back along it, at a wall, and down at the floor ahead.
            const Vector3 dir = k == 0 ? S.ax : k == 1 ? Vector3Negate(S.ax) : k == 2 ? Vector3Add(S.e2, Vector3Scale(S.e1, 0.3f)) : Vector3Subtract(S.e1, S.up);
            c.camera(S.at, Vector3Add(S.at, Vector3Scale(dir, 20.0f)), S.up);
            if (c.t > 1.5) c.grab("look" + std::to_string(k));
            return c.t > 2.0;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside a fungal cave (#1471): for a person to judge"); return true; });
}
