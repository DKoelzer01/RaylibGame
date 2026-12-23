// world/strip2516-mesh (throwaway, #2516): the built water triangles round the dry strip, in the camera line's frame.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <vector>

namespace {
Vector3 LL(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}
double gIdle = -1.0, gStart = -1.0;
}

SCENARIO("world/strip2516-mesh") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("mesh", 600.0, [](ScenarioCtx& c) {
        const float R = c.field->radius;
        const Vector3 at = LL(14.6022635f, 28.1769435f), eyeD = LL(14.5688600f, 28.2034366f);
        Vector3 along = Vector3Subtract(eyeD, at);
        along = Vector3Normalize(Vector3Subtract(along, Vector3Scale(at, Vector3DotProduct(along, at))));
        const Vector3 side = Vector3CrossProduct(at, along);
        const Vector3 mid = Vector3Scale(Vector3Normalize(Vector3Add(at, Vector3Scale(along, 24.0f / R))), R + 294.0f);
        if (gStart < 0.0) {
            gStart = c.wall;
            WaterTriangleProbe_Set(c.body->id, Vector3SubtractValue(mid, 22.0f), Vector3AddValue(mid, 22.0f));
            c.body->spin = { 0.0f, 0.0f, 0.0f };
        }
        c.camera(Vector3Scale(eyeD, R + 296.57f), Vector3Scale(at, R + 301.33f), eyeD);
        if (!WorldIdle()) gIdle = -1.0;
        else if (gIdle < 0.0) gIdle = c.wall;
        if (!(c.wall - gStart > 20.0 && gIdle >= 0.0 && c.wall - gIdle > 3.0) && c.wall - gStart < 300.0) return false;
        std::vector<Vector3> t;
        WaterTriangleProbe_Take(t);
        printf("mesh: %zu triangles after %.0f s\n", t.size() / 3, c.wall - gStart);
        constexpr int X0 = 10, X1 = 40, U0 = -12, U1 = 12;
        static float flat[X1 - X0][U1 - U0], lo[X1 - X0][U1 - U0], hi[X1 - X0][U1 - U0], steep[X1 - X0][U1 - U0];
        for (int i = 0; i < X1 - X0; ++i)
            for (int j = 0; j < U1 - U0; ++j) { flat[i][j] = steep[i][j] = 0.0f; lo[i][j] = 1e9f; hi[i][j] = -1e9f; }
        for (size_t k = 0; k + 2 < t.size(); k += 3) {
            const Vector3 a = t[k], b = t[k + 1], d = t[k + 2];
            if (std::max({ Vector3Distance(a, b), Vector3Distance(b, d), Vector3Distance(d, a) }) > 1.9f) continue; // level 0 only
            const Vector3 cr = Vector3CrossProduct(Vector3Subtract(b, a), Vector3Subtract(d, a));
            const float area = 0.5f * Vector3Length(cr);
            if (area < 1e-5f) continue;
            const Vector3 m = Vector3Scale(Vector3Add(Vector3Add(a, b), d), 1.0f / 3.0f), up = Vector3Normalize(m);
            const Vector3 rel = Vector3Scale(Vector3Subtract(up, at), R);
            const int x = (int)floorf(Vector3DotProduct(rel, along)) - X0, u = (int)floorf(Vector3DotProduct(rel, side)) - U0;
            if (x < 0 || u < 0 || x >= X1 - X0 || u >= U1 - U0) continue;
            const float z = Vector3Length(m) - R;
            if (fabsf(Vector3DotProduct(cr, up)) / (2.0f * area) > 0.87f) flat[x][u] += area; else steep[x][u] += area;
            lo[x][u] = std::min(lo[x][u], z);
            hi[x][u] = std::max(hi[x][u], z);
        }
        printf("mesh: rows s, columns u %d..%d (1 m): . no water, F flat only, S steep only (30+ deg), B both, x2 = two heights (>0.5 m apart)\n", U0, U1);
        for (int i = 0; i < X1 - X0; ++i) {
            printf("mesh: map %2d ", i + X0);
            for (int j = 0; j < U1 - U0; ++j) {
                const bool f = flat[i][j] > 0.05f, st = steep[i][j] > 0.05f;
                putchar(!f && !st ? '.' : f && st ? 'B' : f ? 'F' : 'S');
            }
            float z0 = 1e9f, z1 = -1e9f, fa = 0.0f, sa = 0.0f;
            for (int j = 0; j < U1 - U0; ++j) { z0 = std::min(z0, lo[i][j]); z1 = std::max(z1, hi[i][j]); fa += flat[i][j]; sa += steep[i][j]; }
            printf("  alt %.2f..%.2f flat %.1f m2 steep %.1f m2\n", z0 > 1e8f ? 0.0f : z0, z1 < -1e8f ? 0.0f : z1, fa, sa);
        }
        fflush(stdout);
        return true;
    });
}
