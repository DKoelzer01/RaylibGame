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

SCENARIO("world/swamp-rivers") {
    s.tags = { "terrain", "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 1.0 && WorldIdle(); });
    s.step("river points in swamps", 150.0, [](ScenarioCtx& c) {
        if (!c.field) { c.fail("no planet"); return true; }
        const PlanetField& pf = *c.field;
        const RiverNetwork* net = pf.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        auto smooth = [](float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); };
        long n = 0, over3 = 0;
        float worst = 0.0f;
        double levelSum = 0.0;
        net->forEachCentrePoint(25.0f, [&](Vector3 d, float level, float depth) {
            // The swamp's weight as PlanetField::biomeShape has it (moist and warm lowland), at the water's height.
            const PlanetField::Climate cl = pf.climateAt(d, level);
            const float swamp = smooth(0.7f, 0.82f, cl.moist) * smooth(9.0f, 15.0f, cl.temp) * (1.0f - smooth(60.0f, 110.0f, level));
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
        c.check("river points in swamps", n >= 100, TextFormat("%ld", n));
        c.lt("swamp river bed over 3 m above the ground (%, GUESS budget)", share, 0.5);
        return true;
    });
}
