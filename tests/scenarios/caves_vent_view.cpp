// caves/vent-view (#1471): a look inside a geothermal vent field - among the roomy cave passages of the Volcanic
// underground region (underground.h) nearest the start, the one whose walls and floor show the most sulfur crust: the
// eye on its axis, lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT), turned along the passage both ways, to a wall
// and down once the terrain there is built. Checks: vent fields exist but are not everywhere (some passages have crust,
// most of the sampled ones have little), and the chosen one is crusted on a third of the ground the rays meet or more.
// The pictures are kept for a person to judge.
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
constexpr int kRays = 48;       // 24 level, 24 at 45 degrees down
constexpr int kPassages = 80;   // passages sampled for their crust
}

SCENARIO("caves/vent-view") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest vent field", 60.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        auto depth = [&](Vector3 p) { return f.radius + f.elevation(Vector3Normalize(p)) - Vector3Length(p); };
        // Volcanic ground over the planet: 4000 evenly spread directions (~3.4 km apart), 120 m down, nearest the start first.
        constexpr int kDirs = 4000;
        std::vector<std::pair<float, Vector3>> volcanic; // distance from the start along the ground, the point 120 m down
        for (int i = 0; i < kDirs; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / kDirs, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            const float e = f.elevation(d);
            if (e < 5.0f) continue;
            const Vector3 p = Vector3Scale(d, f.radius + e - 120.0f);
            if (Underground_RegionAt(f, p) == UndergroundRegion::Volcanic) volcanic.push_back({ f.radius * Vector3Distance(d, home), p });
        }
        std::sort(volcanic.begin(), volcanic.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        c.metric("volcanic ground (share of 4000 directions)", (float)volcanic.size() / kDirs, "");
        // The ground the rays from a point meet (as a mesh vertex there reads it: at the cave's surface): how many, and how
        // many are sulfur crust.
        auto crustAt = [&](Vector3 at, Vector3 e1, Vector3 e2, Vector3 up, int& hit) {
            int crust = 0;
            hit = 0;
            for (int i = 0; i < kRays; ++i) {
                const float a = 2.0f * PI * (i % 24) / 24.0f;
                Vector3 dir = Vector3Add(Vector3Scale(e1, cosf(a)), Vector3Scale(e2, sinf(a)));
                if (i >= 24) dir = Vector3Normalize(Vector3Subtract(dir, up));
                for (float t = 0.25f; t < 40.0f; t += 0.2f) {
                    const Vector3 p = Vector3Add(at, Vector3Scale(dir, t));
                    const float base = f.baseDensity(p);
                    if (base < ISO_LEVEL) continue;
                    ++hit;
                    crust += f.material(p, base) == VoxelMaterial::SulfurCrust;
                    break;
                }
            }
            return crust;
        };
        // Roomy passages 50-240 m down in the Volcanic region, round the nearest volcanic ground: the most crusted one.
        std::vector<PlanetField::CaveSpan> spans;
        int sampled = 0, withCrust = 0, bare = 0, bestCrust = -1, bestHit = 0;
        for (size_t k = 0; k < volcanic.size() && k < 12 && sampled < kPassages; ++k) {
            const Vector3 p = volcanic[k].second;
            f.caveSpansNear(Vector3SubtractValue(p, 250.0f), Vector3AddValue(p, 250.0f), spans);
            for (const auto& sp : spans) {
                if (sampled >= kPassages) break;
                const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
                const float dm = depth(m);
                if (sp.kind != 0 || std::min(sp.ra, sp.rb) < 2.5f || dm < 50.0f || dm > 240.0f) continue;
                if (Underground_RegionAt(f, m) != UndergroundRegion::Volcanic || f.baseDensity(m) >= ISO_LEVEL) continue;
                const Vector3 up = Vector3Normalize(m), ax = Vector3Normalize(Vector3Subtract(sp.b, sp.a));
                const Vector3 e1 = Vector3Normalize(Vector3Subtract(ax, Vector3Scale(up, Vector3DotProduct(ax, up))));
                const Vector3 e2 = Vector3CrossProduct(up, e1);
                int hit = 0;
                const int crust = crustAt(m, e1, e2, up, hit);
                ++sampled;
                withCrust += crust > 0;
                bare += 6 * crust < hit;
                if (hit >= kRays / 2 && crust > bestCrust) {
                    bestCrust = crust; bestHit = hit;
                    S.found = true; S.at = m; S.up = up; S.ax = ax; S.e1 = e1; S.e2 = e2;
                    c.metric("vent field distance from the start (m)", volcanic[k].first, "m");
                }
            }
        }
        if (!c.check("a passage in the Volcanic region", S.found)) { c.fail("no volcanic cave"); return true; }
        c.metric("vent field depth under the surface (m)", depth(S.at), "m");
        c.metric("passages sampled", (float)sampled, "");
        c.metric("passages with sulfur crust", (float)withCrust, "");
        c.metric("passages with little or none (under a sixth of the rays)", (float)bare, "");
        c.metric("rays meeting ground", (float)bestHit, "");
        c.metric("rays meeting the sulfur crust", (float)bestCrust, "");
        c.check("the most crusted passage has crust on a third or more of the ground the rays meet", 3 * bestCrust >= bestHit, std::to_string(bestCrust) + " of " + std::to_string(bestHit));
        c.check("vent fields are patches, not everywhere (half or more of the passages have little or none)", 2 * bare >= sampled, std::to_string(bare) + " of " + std::to_string(sampled));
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
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside a geothermal vent field (#1471): for a person to judge"); return true; });
}
