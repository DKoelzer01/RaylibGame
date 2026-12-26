// diag (#6398), not for merge: what the flat blue under seed 1234 pond 266 is.
#include "scenario.h"
#include "player.h"
#include "voxel.h"
#include "rivers.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>

namespace {
int gView = 0, gCalm = 0;
float gFrom = -1;
Vector3 gBlue{ 0, 0, 0 };
}

SCENARIO("diag/blue266") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = {};
    s.timeout = 880.0;
    s.loading = [] { gCalm = 0; };
    s.step("shots", 860.0, [](ScenarioCtx& c) {
        c.waitingForWall("the site");
        if (gFrom < 0 && gView == 0 && (c.T < 1.0 || !WorldIdle())) return false;
        const Vector3 dir = Vector3Normalize({ 0.6802247f, 0.5137791f, -0.5228053f });
        const float R = c.field->radius, level = 866.2f, ground = 863.37f, dist = 114.0f;
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(dir, Vector3{ 0, 1, 0 }));
        const float top = std::max(level, ground);
        Vector3 at = Vector3Scale(dir, R + ground);
        Vector3 eye = Vector3Add(Vector3Scale(dir, R + top + dist * 0.55f), Vector3Scale(side, dist));
        Vector3 up = dir;
        if (gView == 1) { const Vector3 step = Vector3Scale(side, -100.0f); eye = Vector3Add(eye, step); at = Vector3Add(at, step); }
        if (gView == 2) {
            const Vector3 bd = Vector3Normalize(gBlue);
            at = gBlue;
            eye = Vector3Scale(bd, Vector3Length(gBlue) + 160.0f);
            up = Vector3Scale(side, -1.0f);
        }
        if (gFrom < 0) {
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(dir, R + top + 8.0f)));
            player.flyMode = true;
            gFrom = c.t;
        }
        c.camera(eye, at, up);
        if (!WorldIdle()) gCalm = 0; else ++gCalm;
        if (c.t - gFrom < 40.0f || gCalm < 600) return false;
        static const char* kName[3] = { "a-same", "b-on100", "c-down" };
        c.shot(kName[gView], 100.0);
        const int px[8][2] = { { 80, 450 }, { 250, 500 }, { 480, 480 }, { 650, 430 }, { 870, 390 }, { 300, 380 }, { 480, 320 }, { 480, 270 } };
        for (const auto& q : px) {
            const Ray ray = GetScreenToWorldRay({ (float)q[0] * GetScreenWidth() / 960.0f, (float)q[1] * GetScreenHeight() / 540.0f }, c.world.camera);
            const Vector3 o = c.body->toLocal(ray.position);
            const Vector3 d = Vector3Normalize(Vector3Subtract(c.body->toLocal(Vector3Add(ray.position, ray.direction)), o));
            bool hit = false;
            for (float t = 0.5f; t < 3000.0f; t += 0.5f) {
                const Vector3 p = Vector3Add(o, Vector3Scale(d, t));
                const Vector3 pd = Vector3Normalize(p);
                const float alt = Vector3Length(p) - R, e = c.field->elevation(pd), w = c.field->waterElevation(pd);
                if (alt <= e || (w > PlanetField::kNoWater && alt <= w)) {
                    const Vector3 in = Vector3Scale(pd, R + e - 1.0f);
                    printf("PROBE %s px %d %d: t %.0f ground %.1f water %.1f %s base-density-1m-under %.2f\n", kName[gView], q[0], q[1], t, e,
                           w > PlanetField::kNoWater ? w : -1.0f, alt <= e ? "GROUND" : "WATER", c.field->baseDensity(in));
                    if (gView == 0 && q[0] == 250) gBlue = p;
                    hit = true;
                    break;
                }
            }
            if (!hit) printf("PROBE %s px %d %d: no hit (sky)\n", kName[gView], q[0], q[1]);
        }
        fflush(stdout);
        gFrom = -1;
        gCalm = 0;
        return ++gView >= 3;
    });
}
