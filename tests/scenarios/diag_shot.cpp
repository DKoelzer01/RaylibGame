// diag (#6398), not for merge: pictures of lake and pond sites (from diag/s0-lake-fix-6398).
#include "scenario.h"
#include "player.h"
#include "voxel.h"
#include "rivers.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
struct Site { char name[32]; Vector3 dir; float r, level, ground; };
std::vector<Site> gSites;
int gI = 0, gView = 0, gCalm = 0;
float gFrom = -1;
}

// LAKE_SITES="name x y z r level ground;..." ; each site from the air (two views), at the same eyes in any run.
SCENARIO("diag/lake-shot") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = {}; // --sun from the command line (--day would override it)
    s.timeout = 880.0;
    s.loading = [] { gCalm = 0; };
    s.step("shots", 860.0, [](ScenarioCtx& c) {
        c.waitingForWall("the sites");
        if (gSites.empty()) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            std::string all = getenv("LAKE_SITES") ? getenv("LAKE_SITES") : "";
            for (size_t a = 0; a < all.size();) {
                size_t b = all.find(';', a); if (b == std::string::npos) b = all.size();
                Site t{};
                if (sscanf(all.substr(a, b - a).c_str(), "%31s %f %f %f %f %f %f", t.name, &t.dir.x, &t.dir.y, &t.dir.z, &t.r, &t.level, &t.ground) == 7) { t.dir = Vector3Normalize(t.dir); gSites.push_back(t); }
                a = b + 1;
            }
            if (gSites.empty()) { c.fail("no LAKE_SITES"); return true; }
        }
        if (gI >= (int)gSites.size()) return true;
        const Site& t = gSites[gI];
        const float R = c.field->radius;
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(t.dir, fabsf(t.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const float dist = std::clamp(2.0f * t.r, 70.0f, 320.0f);
        const float top = std::max(t.level, t.ground);
        const Vector3 at = Vector3Scale(t.dir, R + t.ground);
        // view 0: oblique; view 1: steeply from above
        const Vector3 eye = Vector3Add(Vector3Scale(t.dir, R + top + dist * (gView ? 1.5f : 0.55f)), Vector3Scale(side, dist * (gView ? 0.25f : 1.0f)));
        if (gFrom < 0) {
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(t.dir, R + top + 8.0f)));
            player.flyMode = true;
            gFrom = c.t;
        }
        c.camera(eye, at, t.dir);
        if (!WorldIdle()) gCalm = 0; else ++gCalm;
        if (c.t - gFrom < 4.0f || gCalm < 90) return false; // 90 idle frames after any loading screen
        c.shot(TextFormat("%s-v%d", t.name, gView), 100.0);
        printf("SHOT %s v%d: ground now %.2f\n", t.name, gView, c.field->elevation(t.dir));
        if (++gView == 2) { gView = 0; ++gI; }
        gFrom = -1;
        gCalm = 0;
        return false;
    });
}

