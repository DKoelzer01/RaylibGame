// world/strip2516 (throwaway, #2516): ground against water round the eye-fall camera's subject at link 85636's basin,
// along the camera's line (s: m from the lip's middle toward the eye, u: m to the side). Headless.
#include "scenario.h"
#include "devriver.h"
#include "rivers.h"
#include "voxel.h"
#include "watersurface.h"
#include <raymath.h>
#include <cstdio>

namespace {
Vector3 LL(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}
}

SCENARIO("world/strip2516") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("measure", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const float R = f.radius, kNone = PlanetField::kNoWater;
        const DevRiver* dev = f.devRiver();
        // the eye-fall camera of mountain-b.patch: its subject (the step 2 fall's lip) and its eye
        const Vector3 at = LL(14.6022635f, 28.1769435f), eye = LL(14.5688600f, 28.2034366f);
        Vector3 along = Vector3Subtract(eye, at);
        along = Vector3Normalize(Vector3Subtract(along, Vector3Scale(at, Vector3DotProduct(along, at))));
        const Vector3 side = Vector3CrossProduct(at, along);
        auto dirAt = [&](float x, float u) { return Vector3Normalize(Vector3Add(at, Vector3Scale(Vector3Add(Vector3Scale(along, x), Vector3Scale(side, u)), 1.0f / R))); };
        int i = 0;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            const int id = i++;
            const Vector3 a = Vector3Scale(Vector3Subtract(Vector3Normalize(l.a), at), R), b = Vector3Scale(Vector3Subtract(Vector3Normalize(l.b), at), R);
            const float sa = Vector3DotProduct(a, along), ua = Vector3DotProduct(a, side), sb = Vector3DotProduct(b, along), ub = Vector3DotProduct(b, side);
            if (std::min(Vector3Length(a), Vector3Length(b)) > 90.0f) return;
            printf("strip: link %d s %.0f u %.0f level %.2f -> s %.0f u %.0f level %.2f width %.1f %.1f lake %d\n", id, sa, ua, l.la, sb, ub, l.lb, l.wa, l.wb, (int)l.inLake);
        });
        for (float fp : { 1.0f, 4.0f }) {
            WaterSurface::Reader drawn(f, fp);
            printf("strip: map fp %.0f: rows s -5..75 (2 m), columns u -30..30 (2 m); W wet, d dry under water's claim, . no water\n", fp);
            for (float x = -5.0f; x <= 75.0f; x += 2.0f) {
                printf("strip: map %4.0f ", x);
                for (float u = -30.0f; u <= 30.0f; u += 2.0f) {
                    const Vector3 d = dirAt(x, u);
                    const float w = f.waterElevation(d, fp), h = f.elevation(d, fp);
                    putchar(w == kNone ? '.' : h < w ? 'W' : 'd');
                }
                printf("\n");
            }
            for (float u : { -10.0f, 0.0f, 10.0f })
                for (float x = 6.0f; x <= 60.0f; x += 2.0f) {
                    const Vector3 d = dirAt(x, u);
                    const float w = f.waterElevation(d, fp), wm = f.waterElevationMesh(d, fp), h = f.elevation(d, fp);
                    float dl = 0.0f, lv = 0.0f, lo = 0.0f;
                    const bool isDev = dev && dev->water(d, dl), lake = net->lakeAt(d, lv, lo);
                    const RiverNetwork::Hit rh = net->nearest(d, 60.0f);
                    printf("strip: at fp %.0f u %.0f s %.0f: ground %.2f water %.2f mesh %.2f drawn %.2f | dev %d | lake %.2f out %.1f | river dist %.1f half %.1f level %.2f\n",
                           fp, u, x, h, w == kNone ? -1.0f : w, wm == kNone ? -1.0f : wm, drawn.drawLevel(d), (int)isDev, lake ? lv : -1.0f, lake ? lo : -1.0f,
                           rh.found ? rh.dist : -1.0f, rh.found ? rh.halfWidth : -1.0f, rh.found ? rh.level : -1.0f);
                }
        }
        // the meshed field (rocks, crags: what is drawn) against the drawn water, down the camera's line
        {
            WaterSurface::Reader drawn(f, 0.5f);
            for (float u = -10.0f; u <= 10.0f; u += 2.5f) {
                printf("col: u %5.1f s/top solid-water (m; + = ground out of the water):", u);
                float run = 0.0f, worst = 0.0f, runAt = 0.0f, bestAt = 0.0f;
                for (float x = 8.0f; x <= 40.0f; x += 0.5f) {
                    const Vector3 d = dirAt(x, u);
                    const float wl = drawn.drawLevel(d);
                    float z = std::max(f.elevation(d, 0.5f), wl) + 6.0f;
                    while (z > 270.0f && f.density(Vector3Scale(d, R + z), nullptr, 0.5f) < ISO_LEVEL) z -= 0.05f;
                    printf(" %.1f/%+.2f/%.2f", x, z - wl, wl);
                    if (z > wl) { if (run == 0.0f) runAt = x; run += 0.5f; if (run > worst) { worst = run; bestAt = runAt; } } else run = 0.0f;
                }
                printf("\n");
                printf("colsum: u %5.1f longest dry run %.1f m from s %.1f\n", u, worst, bestAt);
            }
        }
        fflush(stdout);
        return true;
    });
}
