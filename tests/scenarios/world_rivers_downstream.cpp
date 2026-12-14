// world/rivers-downstream (#2605): the drainage network's own checks, moved out of --test-rivers so the runner runs them
// (the bench's planet-wide statistics after them take over 10 minutes on the headless -O1 build). Along every river the
// level never rises downstream and the width never shrinks; walking the longest river from its source to the sea every
// 5 m through the field's queries, the water surface only falls where there is water to see (5 cm of slack; a level under
// dry ground, e.g. a lake's cells where the ground stands over its level, is no surface), there is water in the channel,
// and the path ends at the sea. Field queries only: no chunks needed.
// Seed 42 (2026-11-30): before #2605 the walk's surface rose 0.715 m where the longest river reached a lake (river 50.04 m,
// lake 50.75 m): the #631 fall-cut pass lowered river nodes onto other rivers' cut valleys under the next lake's level
// (rivers.cpp), and waterElevation gave a lake's margin the lake's level over a lower river (voxel.cpp). After: 0 m.
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <vector>

SCENARIO("world/rivers-downstream") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("the network and the longest river", 150.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const RiverNetwork::Stats st = net->stats();
        float rise = 0.0f, shrink = 0.0f;
        const int links = net->checkDownstream(rise, shrink);
        c.metric("links", (float)links);
        c.metric("mouths", (float)st.mouths);
        c.metric("network: worst level rise downstream (m)", rise, "m");
        c.metric("network: worst narrowing downstream (m)", shrink, "m");
        c.check("rivers reach the sea", links > 100 && st.mouths > 5);
        c.check("levels never rise downstream (network)", rise <= 1e-4f);
        c.check("widths never shrink downstream", shrink <= 1e-4f);

        std::vector<Vector3> dirs;
        std::vector<float> levels;
        net->longestPath(5.0f, dirs, levels);
        float worstUp = 0.0f, prev = 1e30f, dryRun = 0.0f, worstDry = 0.0f;
        size_t worstAt = 0;
        size_t minAt = 0;
        int wet = 0;
        for (size_t i = 0; i < dirs.size(); ++i) {
            const float w = f.waterElevation(dirs[i]);
            const float e = f.elevation(dirs[i]);
            if (w != PlanetField::kNoWater && e < w - 0.2f) {
                if (prev < 1e29f && w - prev > worstUp) { worstUp = w - prev; worstAt = i; }
                if (w < prev) minAt = i;
                prev = std::min(prev, w);
                ++wet; dryRun = 0.0f;
            } else { dryRun += 5.0f; worstDry = std::max(worstDry, dryRun); }
        }
        if (worstUp > 0.0f) {
            const Vector3 d = dirs[worstAt];
            float lv = 0.0f, lo = 0.0f;
            const bool lk = net->lakeAt(d, lv, lo);
            printf("scenario: worst rise %.3f m at point %zu of %zu, dir %.6f,%.6f,%.6f: path level %.2f, water %.2f, ground %.2f, lake %d (level %.2f, %.0f m outside)\n",
                   worstUp, worstAt, dirs.size(), d.x, d.y, d.z, levels[worstAt], f.waterElevation(d), f.elevation(d), lk ? 1 : 0, lv, lo);
            printf("scenario: DIAG2875 lowest water: point %zu of %zu, dir %.6f,%.6f,%.6f: water %.2f, ground %.2f, %s\n", minAt, dirs.size(), dirs[minAt].x, dirs[minAt].y, dirs[minAt].z, f.waterElevation(dirs[minAt]), f.elevation(dirs[minAt]), f.debugColumn(dirs[minAt]).c_str());
            for (const size_t i : { worstAt > 0 ? worstAt - 1 : 0, worstAt + 1 < dirs.size() ? worstAt + 1 : worstAt })
                printf("scenario: DIAG2875 neighbour of worst: point %zu: water %.2f, ground %.2f\n", i, f.waterElevation(dirs[i]), f.elevation(dirs[i]));
            const RiverNetwork::Hit rh = net->nearest(d, 60.0f);
            printf("scenario: DIAG2875 nearest river at worst: found %d, dist %.1f m, level %.2f, half %.1f, depth %.1f, piece %d\n", rh.found ? 1 : 0, rh.dist, rh.level, rh.halfWidth, rh.depth, rh.piece);
        }
        const float wetShare = dirs.empty() ? 0.0f : (float)wet / (float)dirs.size();
        c.metric("longest river (km)", st.longestKm, "km");
        c.metric("walk: worst surface rise downstream (m)", worstUp, "m");
        c.metric("walk: wet share", wetShare);
        c.metric("walk: longest dry run (m)", worstDry, "m");
        c.check("a long river", dirs.size() > 100);
        c.check("the surface never rises walking downstream", worstUp < 0.05f);
        c.check("water in the channel along the river", wetShare > 0.9f);
        c.check("it ends at the sea (or the polar ice shelf)", !dirs.empty() && f.elevation(dirs.back()) < 3.0f);
        float lv2 = 0.0f, lo2 = 0.0f;
        printf("scenario: DIAG2875 summary: worst rise %.3f m at point %zu of %zu: water %.2f, ground %.2f, lake %d\n", worstUp, worstAt, dirs.size(), f.waterElevation(dirs[worstAt]), f.elevation(dirs[worstAt]), net->lakeAt(dirs[worstAt], lv2, lo2) ? 1 : 0);
        return true;
    });
}
