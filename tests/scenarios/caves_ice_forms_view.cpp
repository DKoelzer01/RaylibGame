// caves/ice-forms-view (#1471): a look at the icicles and ice columns of a frozen cave passage - in the Frozen underground
// region (underground.h) nearest the start, the stretch of passage with the most ice formations round it: the eye on the
// passage's axis, lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT), turned to an icicle, along the passage
// both ways and up at the roof once the terrain there is built. Checks: formations exist, each is solid and ice at its
// middle, and each hangs from rock (the ground just over its root is solid: none floats). The pictures are kept for a
// person to judge. With RAYLIBGAME_ICE_FORMS=0 (the A/B) there are none and the first check fails.
#include "cavekinds.h"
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
struct State { bool found = false; Vector3 at{}, up{}, ax{}, to{}; } S; // ax: along the passage; to: toward the nearest formation
}

SCENARIO("caves/ice-forms-view") {
    s.tags = { "caves" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest frozen passage with ice formations", 90.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        auto depth = [&](Vector3 p) { return f.radius + f.elevation(Vector3Normalize(p)) - Vector3Length(p); };
        // Frozen ground over the planet: 4000 evenly spread directions (~3.4 km apart), 60 m down, nearest the start first.
        constexpr int kDirs = 4000;
        std::vector<std::pair<float, Vector3>> frozen;
        for (int i = 0; i < kDirs; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / kDirs, r = sqrtf(1.0f - y * y), a = 2.39996323f * i;
            const Vector3 d = { r * cosf(a), y, r * sinf(a) };
            const float e = f.elevation(d);
            if (e < 5.0f) continue;
            const Vector3 p = Vector3Scale(d, f.radius + e - 60.0f);
            if (Underground_RegionAt(f, p) == UndergroundRegion::Frozen) frozen.push_back({ f.radius * Vector3Distance(d, home), p });
        }
        std::sort(frozen.begin(), frozen.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        c.metric("frozen ground (share of 4000 directions)", (float)frozen.size() / kDirs, "");
        std::vector<PlanetField::CaveSpan> spans;
        int forms = 0, columns = 0, solid = 0, ice = 0, rooted = 0, bestNear = 0;
        for (size_t k = 0; k < frozen.size() && k < 12 && forms < 400; ++k) {
            const Vector3 p = frozen[k].second;
            f.caveSpansNear(Vector3SubtractValue(p, 250.0f), Vector3AddValue(p, 250.0f), spans);
            std::vector<const PlanetField::CaveSpan*> here; // the ice formations of this place
            for (const auto& sp : spans) {
                if (sp.kind != (int)CaveKind::Solid) continue;
                const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
                // (the shallow band's solids over the chambers' depth or in the Frozen region with a tapered or thin shape:
                // a crystal cave's spikes are deeper and not in this region)
                if (depth(m) >= kDepth.frozenMax + 5.0f || Underground_RegionAt(f, m) != UndergroundRegion::Frozen || std::max(sp.ra, sp.rb) > 1.01f) continue;
                here.push_back(&sp);
                ++forms;
                columns += sp.rb > 0.5f * sp.ra;
                const float base = f.baseDensity(m);
                solid += base >= ISO_LEVEL;
                ice += f.materialLod(m, base, 0.0f, Vector3Normalize(m)) == VoxelMaterial::Ice;
                // (a + the root's own reach and a metre more, up: rock there means the formation hangs from the roof)
                rooted += f.baseDensity(Vector3Add(sp.a, Vector3Scale(Vector3Normalize(sp.a), 1.4f * sp.ra + 1.0f))) >= ISO_LEVEL;
            }
            // The eye: on a passage's axis in the open, 7 m along from the point nearest an icicle; the place with the
            // most formations within 18 m wins.
            for (const auto& sp : spans) {
                if (sp.kind != (int)CaveKind::Passage || std::min(sp.ra, sp.rb) < 2.0f) continue;
                const Vector3 ab = Vector3Subtract(sp.b, sp.a);
                const float L = Vector3Length(ab);
                if (L < 14.0f) continue;
                const Vector3 ax = Vector3Scale(ab, 1.0f / L);
                for (const auto* fm : here) {
                    if (fm->rb > 0.5f * fm->ra) continue; // (an icicle to look at; the columns show along the passage)
                    const Vector3 tip = fm->b;
                    const float t = Vector3DotProduct(Vector3Subtract(tip, sp.a), ax);
                    if (t < 0.0f || t > L) continue;
                    const Vector3 on = Vector3Add(sp.a, Vector3Scale(ax, t));
                    if (Vector3Distance(on, tip) > std::max(sp.ra, sp.rb) + 2.0f) continue;
                    const Vector3 eye = Vector3Add(sp.a, Vector3Scale(ax, t > 0.5f * L ? t - 7.0f : t + 7.0f));
                    if (f.baseDensity(eye) >= ISO_LEVEL) continue;
                    int near = 0;
                    for (const auto* o : here) near += Vector3Distance(eye, Vector3Scale(Vector3Add(o->a, o->b), 0.5f)) < 18.0f;
                    if (near > bestNear) {
                        bestNear = near;
                        S.found = true; S.at = eye; S.up = Vector3Normalize(eye); S.ax = ax;
                        S.to = Vector3Normalize(Vector3Subtract(tip, eye));
                        c.metric("frozen passage distance from the start (m)", frozen[k].first, "m");
                    }
                }
            }
        }
        c.metric("ice formations found", (float)forms, "");
        c.metric("of them columns", (float)columns, "");
        c.metric("formations within 18 m of the eye", (float)bestNear, "");
        if (!c.check("ice formations in the Frozen region's passages", forms > 0)) { c.fail("no ice formation"); return true; }
        c.check("every formation is solid at its middle", solid == forms, std::to_string(solid) + " of " + std::to_string(forms));
        c.check("every formation is ice at its middle", ice == forms, std::to_string(ice) + " of " + std::to_string(forms));
        c.check("nine in ten or more hang from rock (solid over the root)", 10 * rooted >= 9 * forms, std::to_string(rooted) + " of " + std::to_string(forms));
        c.check("a passage to look at them from", S.found);
        if (S.found) c.metric("eye depth under the surface (m)", depth(S.at), "m");
        return true;
    });
    s.step("built", 240.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.camera(S.at, Vector3Add(S.at, Vector3Scale(S.to, 20.0f)), S.up);
        c.waitingFor("the cave's terrain built (an idle world)");
        return c.t > 3.0 && WorldIdle();
    });
    for (int k = 0; k < 4; ++k) {
        s.step("look " + std::to_string(k), 4.0, [k](ScenarioCtx& c) {
            if (!S.found) return true;
            if (k == 0 && c.t < 0.05) c.cue();
            // At an icicle, along the passage both ways, and up at the roof ahead.
            const Vector3 dir = k == 0 ? S.to : k == 1 ? S.ax : k == 2 ? Vector3Negate(S.ax) : Vector3Add(S.to, Vector3Scale(S.up, 0.4f));
            c.camera(S.at, Vector3Add(S.at, Vector3Scale(dir, 20.0f)), S.up);
            if (c.t > 1.5) c.grab("look" + std::to_string(k));
            return c.t > 2.0;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("icicles and ice columns in a frozen passage (#1471): for a person to judge"); return true; });
}
