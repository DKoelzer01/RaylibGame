// world/swamp-rivers (#2524, #903): the rivers in swamps lie on the swamp's ground. A swamp's floor sits 2-5 m over the sea,
// far under the land the same place would have without it; the water must follow (#903: rivers stood 24 m in the air over
// swamps while the floor was pulled down after the bake and the levels were not). Every river centre point on the planet
// (25 m apart) whose climate is a full swamp: the bed against the ground under it, as water/river-on-ground measures near
// the start.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include "raymath.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

SCENARIO("world/swamp-rivers") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 1.0 && WorldIdle(); });
    s.step("river points in swamps", 150.0, [](ScenarioCtx& c) {
        if (!c.field) { c.fail("no planet"); return true; }
        const PlanetField& pf = *c.field;
        const RiverNetwork* net = pf.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        long n = 0, over3 = 0;
        float worst = 0.0f;
        double levelSum = 0.0;
        net->forEachCentrePoint(25.0f, [&](Vector3 d, float level, float depth) {
            // The swamp's weight as PlanetField::biomeShape has it (moist and warm lowland), at the water's height.
            const PlanetField::Climate cl = pf.climateAt(d, level);
            const float swamp = PlanetField::swampWeight(cl.temp, cl.moist, level);
            if (swamp < 0.9f) return;
            float lv, lo;
            if (net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return; // a lake's water
            const float over = level - depth - pf.elevation(d, 0.0f);
            ++n;
            levelSum += level;
            if (over > 3.0f) ++over3;
            worst = std::max(worst, over);
        });
        const double share = n ? 100.0 * (double)over3 / (double)n : 0.0;
        c.note(TextFormat("%ld river points in swamps (every 25 m, planet-wide): %ld with the bed over 3 m above the ground (%.2f%%), worst %.1f m; mean water level %.1f m",
                          n, over3, share, worst, n ? levelSum / (double)n : 0.0));
        c.metric("swamp river points", (double)n, "points");
        c.metric("swamp river bed over 3 m above the ground", share, "%");
        c.metric("swamp river mean water level", n ? levelSum / (double)n : 0.0, "m");
        // The swamps' own ground (reported): 400,000 directions over the planet, those on land in a full swamp. A swamp is a
        // low floor, a few metres over the sea.
        long sw = 0, high = 0;
        double groundSum = 0.0;
        for (uint32_t i = 0; i < 400000u; ++i) {
            uint32_t a = i * 2654435761u + 0x2524u; a ^= a >> 15; a *= 0x2c1b3c6du; a ^= a >> 12;
            const Vector3 d = Vector3Normalize({ (float)(int)(a & 1023) - 511.5f, (float)(int)((a >> 10) & 1023) - 511.5f, (float)(int)((a >> 20) & 1023) - 511.5f });
            const float g = pf.elevation(d, 8.0f);
            if (g < 2.0f) continue;
            const PlanetField::Climate cl = pf.climateAt(d, g);
            if (PlanetField::swampWeight(cl.temp, cl.moist, g) < 0.9f) continue;
            ++sw;
            groundSum += g;
            if (g > 12.0f) ++high;
        }
        c.note(TextFormat("%ld of 400000 directions on land in a full swamp: mean ground %.1f m, %.1f%% over 12 m", sw, sw ? groundSum / (double)sw : 0.0, sw ? 100.0 * (double)high / (double)sw : 0.0));
        c.metric("swamp land samples", (double)sw, "points");
        c.metric("swamp mean ground", sw ? groundSum / (double)sw : 0.0, "m");
        c.metric("swamp ground over 12 m", sw ? 100.0 * (double)high / (double)sw : 0.0, "%");
        c.check("river points in swamps", n >= 100, TextFormat("%ld", n));
        c.lt("swamp river bed over 3 m above the ground (%, GUESS budget)", share, 0.5);
        return true;
    });
}

// world/swamp-views (#2524): three swamp rivers for a person to look at (run with RAYLIBGAME_SLIDE_SHOTS=<folder> for one PNG
// a view): the first full-swamp river points of the walk above that lie 3 km apart, each seen from 30 m upstream, 10 m over
// the water. No checks beyond "the sites exist". Nightly tier (three far camera sites).
namespace {
struct SwampView { Vector3 eye, target, up; };
std::vector<SwampView> gSwampViews;
}

SCENARIO("world/swamp-views") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } }; // clear: rain and fog hide the subject
    s.timeout = 600.0;
    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 1.0 && WorldIdle(); });
    s.step("pick the sites", 150.0, [](ScenarioCtx& c) {
        if (!c.field) { c.fail("no planet"); return true; }
        const PlanetField& pf = *c.field;
        const RiverNetwork* net = pf.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const float R = pf.radius;
        gSwampViews.clear(); // (a second run in one process starts over)
        std::vector<Vector3> sites;
        Vector3 prev = { 0.0f, 0.0f, 0.0f };
        net->forEachCentrePoint(25.0f, [&](Vector3 d, float level, float depth) {
            const Vector3 before = prev;
            prev = d;
            if (gSwampViews.size() >= 3) return;
            const float gap = Vector3Distance(before, d) * R; // the walk's last point: 25 m back on the same link, else another link
            if (gap < 20.0f || gap > 30.0f) return;
            const PlanetField::Climate cl = pf.climateAt(d, level);
            if (PlanetField::swampWeight(cl.temp, cl.moist, level) < 0.9f) return;
            float lv, lo;
            if (net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return;
            for (const Vector3& o : sites)
                if (Vector3Distance(o, d) * R < 3000.0f) return;
            sites.push_back(d);
            const Vector3 along = Vector3Normalize(Vector3Subtract(d, before));
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, along));
            const Vector3 eyeDir = Vector3Normalize(Vector3Add(d, Vector3Add(Vector3Scale(along, -30.0f / R), Vector3Scale(side, 6.0f / R))));
            const float eyeH = std::max(level + 10.0f, pf.elevation(eyeDir, 0.0f) + 3.0f); // never inside the ground, #1428
            gSwampViews.push_back({ Vector3Scale(eyeDir, R + eyeH), Vector3Scale(d, R + level), eyeDir });
            c.note(TextFormat("swamp-%d: water %.1f m, depth %.1f m, ground at the centre %.1f m; lat %.4f lon %.4f", (int)sites.size() - 1, level, depth,
                              pf.elevation(d, 0.0f), asinf(d.y) * RAD2DEG, atan2f(d.z, d.x) * RAD2DEG));
        });
        c.check("three swamp rivers 3 km apart", gSwampViews.size() == 3);
        return true;
    });
    for (int k = 0; k < 3; ++k) {
        s.step("look " + std::to_string(k), 120.0, [k](ScenarioCtx& c) {
            if ((size_t)k >= gSwampViews.size()) return true;
            const SwampView& v = gSwampViews[k];
            c.camera(v.eye, v.target, v.up);
            if (c.t < 0.05) c.cue();
            c.waitingFor("the terrain at the swamp built (an idle world)");
            if (c.t < 3.0 || !WorldIdle()) return false;
            c.grab("swamp-" + std::to_string(k));
            return true;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("swamp rivers (#2524): for a person to judge"); return true; });
}
