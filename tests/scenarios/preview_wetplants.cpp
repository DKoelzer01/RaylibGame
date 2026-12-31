// preview/wetplants (#2516): count trees and bushes whose ground is under the water the game draws,
// in a real export file. A check only: it changes no placement. Without --baked-preview it reports SKIP.
#include "scenario.h"
#include "bakedpreview.h"
#include "trees.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unordered_set>
#include <vector>

SCENARIO("preview/wetplants") {
    s.tags = { "preview", "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 600.0;

    s.step("count", 600.0, [](ScenarioCtx& c) {
        if (!c.field->preview) { c.skip("no --baked-preview file: nothing was counted"); return true; }
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const PlanetField& f = *c.field;
        std::vector<std::pair<double, double>> centres;
        for (const char* name : { "entrance", "mouth", "passage", "spring", "steep", "lake", "hill", "valley", "river", "face", "under", "under2", "under3", "slope", "slopeup", "side" })
            if (const bakedfile::Point* p = f.preview->point(name)) centres.push_back({ p->x, p->y });
        for (int i = 0; ; ++i) {
            char name[16]; snprintf(name, sizeof name, "w%03d", i);
            const bakedfile::Point* p = f.preview->point(name);
            if (!p) break;
            centres.push_back({ p->x, p->y });
        }
        double atX = 17100, atY = 18500;
        if (const char* v = getenv("RAYLIBGAME_WETPLANTS_AT")) sscanf(v, "%lf %lf", &atX, &atY);
        for (int ix = -4; ix <= 4; ++ix)
            for (int iy = -4; iy <= 4; ++iy) centres.push_back({ atX + ix * 200.0, atY + iy * 200.0 });
        std::unordered_set<uint64_t> seen;
        long total = 0, wet = 0;
        std::vector<std::string> firstWet;
        std::vector<Plant> plants;
        for (const auto& [x, y] : centres) {
            plants.clear();
            Trees_CollectScatter(f, (uint32_t)f.foliageSeed, f.preview->toDir(x, y, f.radius), plants);
            for (const Plant& p : plants) {
                if (p.stone() || !seen.insert(p.id).second) continue;
                ++total;
                float level = 0;
                const float ground = Vector3Length(p.base) - f.radius + 0.15f;
                if (f.preview->water(Vector3Normalize(p.base), f.radius, level) && ground < level) {
                    ++wet;
                    if (firstWet.size() < 10) {
                        double px = 0, py = 0;
                        f.preview->toStack(Vector3Normalize(p.base), f.radius, px, py);
                        char line[128];
                        snprintf(line, sizeof line, "wet at %.1f %.1f ground %.2f level %.2f", px, py, (double)ground, (double)level);
                        firstWet.push_back(line);
                    }
                }
            }
        }
        c.note("plants looked at " + std::to_string(total) + ", standing in water " + std::to_string(wet));
        for (const std::string& line : firstWet) c.note(line);
        c.eq("plants standing in water", (double)wet, 0.0);
        c.check("plants were looked at", total > 0);
        return true;
    });
}
