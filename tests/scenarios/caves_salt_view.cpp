// caves/salt-view (#1471): a look inside a salt cavern - among the roomy cave passages of the Salt underground region
// (underground.h: sedimentary rock under dry ground) nearest the start, the one showing the most salt and nitre: the eye
// on its axis, lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT), turned along the passage both ways, to a wall and
// down once the terrain there is built. Checks: salt seams and floor crust on a quarter or more of the ground the rays
// meet, but not on all of it (rock shows between the seams), and nitre on some of the walls. The pictures are kept for
// a person to judge.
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
constexpr int kPassages = 60;   // passages sampled
}

SCENARIO("caves/salt-view") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest salt cavern", 60.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        auto depth = [&](Vector3 p) { return f.radius + f.elevation(Vector3Normalize(p)) - Vector3Length(p); };
        // Salt ground over the planet: 4000 evenly spread directions (~3.4 km apart), 100 m down, nearest the start first.
        constexpr int kDirs = 4000;
        std::vector<std::pair<float, Vector3>> salt; // distance from the start along the ground, the point 100 m down
        for (int i = 0; i < kDirs; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / kDirs, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            const float e = f.elevation(d);
            if (e < 5.0f) continue;
            const Vector3 p = Vector3Scale(d, f.radius + e - 100.0f);
            if (Underground_RegionAt(f, p) == UndergroundRegion::Salt) salt.push_back({ f.radius * Vector3Distance(d, home), p });
        }
        std::sort(salt.begin(), salt.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        c.metric("salt ground (share of 4000 directions)", (float)salt.size() / kDirs, "");
        // The ground the rays from a point meet (as a mesh vertex there reads it: at the cave's surface).
        auto lookAt = [&](Vector3 at, Vector3 e1, Vector3 e2, Vector3 up, int& hit, int& nitre) {
            int crust = 0;
            hit = 0; nitre = 0;
            for (int i = 0; i < kRays; ++i) {
                const float a = 2.0f * PI * (i % 24) / 24.0f;
                Vector3 dir = Vector3Add(Vector3Scale(e1, cosf(a)), Vector3Scale(e2, sinf(a)));
                if (i >= 24) dir = Vector3Normalize(Vector3Subtract(dir, up));
                for (float t = 0.25f; t < 40.0f; t += 0.2f) {
                    const Vector3 p = Vector3Add(at, Vector3Scale(dir, t));
                    const float base = f.baseDensity(p);
                    if (base < ISO_LEVEL) continue;
                    ++hit;
                    // (the surface's normal, out of the rock: the rules tell floor, wall and roof by it)
                    const float h = 0.3f;
                    const Vector3 g = { f.baseDensity({ p.x + h, p.y, p.z }) - f.baseDensity({ p.x - h, p.y, p.z }),
                                        f.baseDensity({ p.x, p.y + h, p.z }) - f.baseDensity({ p.x, p.y - h, p.z }),
                                        f.baseDensity({ p.x, p.y, p.z + h }) - f.baseDensity({ p.x, p.y, p.z - h }) };
                    const VoxelMaterial m = f.materialLod(p, base, 0.0f, Vector3Normalize(Vector3Negate(g)));
                    crust += m == VoxelMaterial::SaltCrust;
                    nitre += m == VoxelMaterial::NitreCrust;
                    break;
                }
            }
            return crust;
        };
        std::vector<PlanetField::CaveSpan> spans;
        int sampled = 0, withNitre = 0, bestScore = -1, bestSalt = 0, bestNitre = 0, bestHit = 0, allHit = 0, allSalt = 0;
        for (size_t k = 0; k < salt.size() && k < 12 && sampled < kPassages; ++k) {
            const Vector3 p = salt[k].second;
            f.caveSpansNear(Vector3SubtractValue(p, 250.0f), Vector3AddValue(p, 250.0f), spans);
            for (const auto& sp : spans) {
                if (sampled >= kPassages) break;
                const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
                const float dm = depth(m);
                if (sp.kind != 0 || std::min(sp.ra, sp.rb) < 2.5f || dm < kDepth.saltMin + 10.0f || dm > kDepth.saltMax - 30.0f) continue;
                if (Underground_RegionAt(f, m) != UndergroundRegion::Salt || f.baseDensity(m) >= ISO_LEVEL) continue;
                const Vector3 up = Vector3Normalize(m), ax = Vector3Normalize(Vector3Subtract(sp.b, sp.a));
                const Vector3 e1 = Vector3Normalize(Vector3Subtract(ax, Vector3Scale(up, Vector3DotProduct(ax, up))));
                const Vector3 e2 = Vector3CrossProduct(up, e1);
                int hit = 0, nitre = 0;
                const int crust = lookAt(m, e1, e2, up, hit, nitre);
                ++sampled;
                withNitre += nitre > 0;
                allHit += hit; allSalt += crust;
                // The one to look at: salt, rock and nitre all in view (nitre counts double: it is the rarer).
                const int score = std::min(crust, hit - crust) + 2 * nitre;
                if (hit >= kRays / 2 && score > bestScore) {
                    bestScore = score; bestSalt = crust; bestNitre = nitre; bestHit = hit;
                    S.found = true; S.at = m; S.up = up; S.ax = ax; S.e1 = e1; S.e2 = e2;
                    c.metric("salt cavern distance from the start (m)", salt[k].first, "m");
                }
            }
        }
        if (!c.check("a passage in the Salt region", S.found)) { c.fail("no salt cavern"); return true; }
        c.metric("salt cavern depth under the surface (m)", depth(S.at), "m");
        c.metric("passages sampled", (float)sampled, "");
        c.metric("passages with nitre in view", (float)withNitre, "");
        c.metric("rays meeting ground", (float)bestHit, "");
        c.metric("rays meeting salt", (float)bestSalt, "");
        c.metric("rays meeting nitre", (float)bestNitre, "");
        // (over all the passages sampled: the one looked at is picked for showing the most)
        c.check("salt on a quarter or more of the ground the rays meet", 4 * allSalt >= allHit, std::to_string(allSalt) + " of " + std::to_string(allHit));
        c.check("rock or nitre shows between the seams (salt on four fifths or less)", 5 * allSalt <= 4 * allHit, std::to_string(allSalt) + " of " + std::to_string(allHit));
        c.check("nitre in view in a third or more of the passages", 3 * withNitre >= sampled, std::to_string(withNitre) + " of " + std::to_string(sampled));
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
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("inside a salt cavern (#1471): for a person to judge"); return true; });
}
