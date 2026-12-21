// world/rivers-diag2875 (#2875): a measurement run, not a gate - the reviewer reads stdout. Along the longest river of seed
// 2554's network every 5 m where the surface rises more than 0.5 m over the last wet one (#2605's slack): the ground, the
// lake, the river link, its pieces and the chain down to the next lake link, so a perched reach can be read where it stands.
// Field queries only: no chunks needed.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
// The four switches the river build reads, as they stand in this process: "(unset)" when the runner set none.
void PrintEnv() {
    const char* names[] = { "RAYLIBGAME_LAKE_SPILL", "RAYLIBGAME_STILL_WATER", "RAYLIBGAME_RIVER_FALL_CUT", "RAYLIBGAME_RIVER_PROFILE" };
    for (const char* name : names) {
        const char* v = getenv(name);
        printf("diag2875: env %s = %s\n", name, v != nullptr ? v : "(unset)");
    }
}
}

SCENARIO("world/rivers-diag2875") {
    // #4787: seed 2554 is the point of this run; it cold-bakes on purpose (tag bakes exempts it from the #2434 unexpected-cold-bake check).
    s.tags = { "world", "water", "terrain", "bakes" };
    s.world = ScenarioWorld::Planet;
    s.seed = 2554;
    s.timeout = 1200.0;
    s.record = false;
    s.step("an idle world", 600.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("diagnostics", 900.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        PrintEnv();
        float rise = 0.0f, shrink = 0.0f;
        const int links = net->checkDownstream(rise, shrink);
        printf("diag2875: %d links checked, %d mouths, worst level rise downstream %.3f m, worst narrowing downstream %.3f m\n",
               links, net->stats().mouths, rise, shrink);

        std::vector<Vector3> dirs;
        std::vector<float> levels;
        net->longestPath(5.0f, dirs, levels);
        float worstUp = 0.0f, prev = 1e30f;
        size_t worstAt = 0;
        std::vector<size_t> spikes;
        for (size_t i = 0; i < dirs.size(); ++i) {
            const float w = f.waterElevation(dirs[i]);
            const float e = f.elevation(dirs[i]);
            if (w != PlanetField::kNoWater && e < w - 0.2f) {
                if (prev < 1e29f && w - prev > worstUp) { worstUp = w - prev; worstAt = i; }
                prev = std::min(prev, w);
                if (w - prev > 0.5f) spikes.push_back(i); // (after the min: never over the dry ground behind)
            } else { prev = 1e30f; }
        }
        printf("diag2875: walk %zu points every 5 m, worst rise %.3f m at point %zu\n", dirs.size(), worstUp, worstAt);
        if (spikes.empty()) {
            printf("diag2875: no rise of 0.5 m or more along the walk\n");
            c.check("a long path", dirs.size() > 100);
            return true;
        }
        // Clusters: rises within 30 indices of each other are the same reach.
        std::vector<std::vector<size_t>> clusters;
        for (const size_t i : spikes) {
            if (!clusters.empty() && i - clusters.back().back() <= 30) clusters.back().push_back(i);
            else clusters.push_back({ i });
        }
        printf("diag2875: %zu rises of 0.5 m or more in %zu clusters\n", spikes.size(), clusters.size());
        const size_t kClusters = std::min<size_t>(2, clusters.size());
        for (size_t k = 0; k < kClusters; ++k) {
            const size_t i0 = clusters[k].front();
            const size_t lo = i0 >= 8 ? i0 - 8 : 0;
            const size_t hi = std::min(i0 + 8, dirs.size() - 1);
            printf("diag2875: cluster %zu of %zu, centre point %zu of %zu\n", k + 1, kClusters, i0, dirs.size());
            for (size_t i = lo; i <= hi; ++i) {
                const Vector3 d = dirs[i];
                const float w = f.waterElevation(d);
                const float e = f.elevation(d);
                printf("diag2875: point %zu of %zu: water %.2f m, ground %.2f m, network level %.2f m\n", i, dirs.size(), w, e, levels[i]);
                float lv = 0.0f, lo = 0.0f;
                int lid = -1;
                const bool lk = net->lakeAt(d, lv, lo, lid);
                printf("diag2875: point %zu: lake %d, level %.2f m, %.0f m outside its cells\n", i, lk ? 1 : 0, lv, lo);
                if (lid >= 0) {
                    const RiverNetwork::LakeInfo li = net->lakeInfo(lid);
                    printf("diag2875: point %zu: lake %d: level %.2f m, radius %.0f m, depth %.2f m, %d cells\n", i, lid, li.level, li.r, li.depth, li.cells);
                }
                const RiverNetwork::Hit hn = net->nearest(d, 60.0f); // the river nearest this point
                printf("diag2875: point %zu: nearest river %d, %.1f m off, level %.2f m, half width %.1f m, depth %.2f m, piece %d\n",
                       i, hn.found ? 1 : 0, hn.dist, hn.level, hn.halfWidth, hn.depth, hn.piece);
                int n = 0;
                net->forEachPieceNearId(d, 40.0f, [&](int piece, float dist, float vlv, float t) {
                    if (n++ < 12) printf("diag2875: point %zu: piece %d at %.1f m, level %.2f m, %.2f along it\n", i, piece, dist, vlv, t);
                });
            }
            // The hit at the cluster's centre (the chain starts from its piece) and every link: all[p] is piece p.
            const RiverNetwork::Hit h = net->nearest(dirs[i0], 60.0f);
            std::vector<RiverNetwork::Link> all;
            net->forEachLink([&](const RiverNetwork::Link& l) { all.push_back(l); });
            // The hit's link and every piece within 12 m of the centre: the reach's own links.
            for (int p = 0; p < (int)all.size(); ++p) {
                float dist = 1e30f;
                net->forEachPieceNearId(dirs[i0], 60.0f, [&](int piece, float dd, float, float) {
                    if (piece == p) dist = dd;
                });
                if (p != h.piece && dist >= 12.0f) continue;
                printf("diag2875: link %d: %.2f m -> %.2f m, widths %.1f m / %.1f m, %s a lake; ground at its ends %.2f m / %.2f m\n",
                       p, all[p].la, all[p].lb, all[p].wa, all[p].wb, all[p].inLake ? "in" : "not",
                       f.elevation(Vector3Normalize(all[p].a)), f.elevation(Vector3Normalize(all[p].b)));
            }
            int q = net->downstreamPiece(h.piece);
            for (int step = 0; step < 25 && q >= 0; ++step) {
                printf("diag2875: chain %d: piece %d: %.2f m -> %.2f m, %s a lake\n", step, q, all[q].la, all[q].lb, all[q].inLake ? "in" : "not");
                if (all[q].inLake) { printf("diag2875: chain reaches a lake link\n"); break; }
                q = net->downstreamPiece(q);
            }
        }
        c.check("a long path", dirs.size() > 100);
        return true;
    });
    // (#2875) Do not hand the seed-2554 bake to the shared bench cache: Scenario_Shutdown gives back
    // <WorldSavePath()>+".erosion" when the run baked (src/space/scenario.cpp:756-771, no seed check).
    // Delete the scratch copy so there is nothing to give back. Never touch the shared cache itself.
    s.step("drop the scratch bake", 60.0, [](ScenarioCtx& c) {
        const std::string bake = std::string(WorldSavePath()) + ".erosion";
        if (std::remove(bake.c_str()) == 0) printf("diag2875: removed the scratch erosion bake %s\n", bake.c_str());
        else printf("diag2875: no scratch erosion bake at %s\n", bake.c_str());
        return true;
    });
}
