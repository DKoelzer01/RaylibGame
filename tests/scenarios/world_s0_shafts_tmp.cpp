#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include "bodies.h"
#include <raymath.h>
#include <set>
#include <tuple>
#include <string>
#include <vector>

SCENARIO("world/s0-shafts-count") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("count", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!net) return c.T > 100.0;
        std::vector<RiverNetwork::Link> links;
        net->forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake) links.push_back(l); });
        std::set<std::tuple<int, int, int>> all, inBed;
        std::vector<PlanetField::CaveShaft> shafts;
        const double t0 = GetTime();
        size_t done = 0;
        for (const RiverNetwork::Link& l : links) {
            if (GetTime() - t0 > 400.0) break;
            const float w = 0.5f * std::max(l.wa, l.wb) + 8.0f;
            f.shaftsNear(Vector3SubtractValue(Vector3Min(l.a, l.b), w), Vector3AddValue(Vector3Max(l.a, l.b), w), shafts);
            for (const PlanetField::CaveShaft& sh : shafts) {
                const auto key = std::make_tuple((int)sh.top.x, (int)sh.top.y, (int)sh.top.z);
                all.insert(key);
                const RiverNetwork::Hit h = net->nearest(Vector3Normalize(sh.top), 60.0f);
                if (h.found && h.dist <= h.halfWidth + sh.radius) inBed.insert(key);
            }
            ++done;
        }
        c.note("SHAFTS links " + std::to_string(done) + "/" + std::to_string(links.size()) + " near-river shafts " + std::to_string(all.size())
               + " in beds " + std::to_string(inBed.size()) + " seconds " + std::to_string(GetTime() - t0));
        for (const auto& k : inBed) c.note("SHAFT in bed at " + std::to_string(std::get<0>(k)) + " " + std::to_string(std::get<1>(k)) + " " + std::to_string(std::get<2>(k)));
        return true;
    });
}
