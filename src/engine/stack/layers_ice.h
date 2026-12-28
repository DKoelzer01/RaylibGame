#ifndef STACK_LAYERS_ICE_H
#define STACK_LAYERS_ICE_H

// (#2516 new stack) Layer 3, simple: glaciers, cold regions only. No time stepping: ice runs down the river tree of the
// irregular mesh (the same points as the coarse rivers' mesh, one flood over the ground they left), gaining above the snow line and melting below it; where enough arrives, the valley is cut deeper and widened to
// a U, and a low ridge (moraine) is left at the end of each tongue. A SOLVE layer, serial; minima and maxima of stamps and
// sums down a tree, so no result depends on an order. Ground with no ice is left as it was.
#include "layers_mesh.h"

namespace stack {

// Inputs: height, rain. Settings: ela_m (snow line in the coldest places), warm_m (in warm ones), cold_at (noise value from
// which it gets cold), min (ice flux in points x m of snow surplus from which a glacier counts), thick (permille of
// sqrt(flux), m), erode (cut as permille of the thickness), space (m between the mesh's points, as the coarse rivers').
// Outputs: height mm, ice mm (thickness).
inline void Ice(const Tile& t) {
    const int W = t.w, D = t.h, cell = t.cell;
    const size_t G = (size_t)W * D;
    const int32_t *h = t.in(0), *rain = t.in(1);
    const int32_t elaCold = t.set[0], elaWarm = t.set[1], coldAt = t.set[2], qmin = t.set[3], thick = t.set[4], erode = t.set[5], space = t.set[6];
    int32_t *out = t.out(0), *ice = t.out(1);
    std::copy(h, h + G, out);
    const int64_t x0 = t.i0 * cell, y0 = t.j0 * cell, x1 = x0 + (int64_t)(W - 1) * cell, y1 = y0 + (int64_t)(D - 1) * cell;
    MeshSolve s;
    s.m = MakeMesh(x0, y0, x1, y1, space, t.seed, t.threads);
    s.threads = t.threads;
    s.Size();
    const size_t N = s.m.p.size();
    auto read = [&](const int32_t* f, int64_t x, int64_t y) {
        x = std::clamp(x, x0, x1) - x0; y = std::clamp(y, y0, y1) - y0;
        const int64_t i = std::min<int64_t>(x / cell, W - 2), j = std::min<int64_t>(y / cell, D - 2), rx = x - i * cell, ry = y - j * cell;
        const int32_t* v = f + j * t.stride + i;
        return (int32_t)FloorDiv((v[0] * (cell - rx) + v[1] * rx) * (cell - ry) + (v[t.stride] * (cell - rx) + v[t.stride + 1] * rx) * ry + (int64_t)cell * cell / 2, (int64_t)cell * cell);
    };
    std::vector<int32_t> bal(N);
    bool any = false;
    for (size_t c = 0; c < N; ++c) {
        const int64_t x = s.m.p[c].x, y = s.m.p[c].y;
        s.h[c] = read(h, x, y); s.rain[c] = read(rain, x, y);
        if (x <= x0 || y <= y0 || x >= x1 || y >= y1) s.type[c] = kOutlet;
        const int64_t cold = std::clamp<int64_t>(((int64_t)TurnedNoise(x, y, 70000, t.seed + 301, 2) - coldAt) * 1024 / 12000, 0, 1024);
        const int64_t ela = elaWarm + (elaCold - elaWarm) * cold / 1024; // m
        const int64_t over = std::clamp<int64_t>(s.h[c] / 1000 - ela, -600, 400);
        bal[c] = s.h[c] <= 0 ? -600 : (int32_t)(over * (over > 0 ? std::clamp(s.rain[c], 200, 2000) : 1000) / 1000);
        any = any || bal[c] > 0;
    }
    if (!any) return;
    SolveMesh(s); // steps 0: the flood and the receivers only
    auto below = [&](size_t c) -> int64_t { return s.rcv[c]; };
    std::vector<int64_t> q(N, 0);
    std::vector<uint8_t> donors(N, 0);
    std::vector<int32_t> list; list.reserve(N);
    for (size_t c = 0; c < N; ++c) if (const int64_t r = below(c); r >= 0) ++donors[r];
    for (size_t c = 0; c < N; ++c) if (!donors[c]) list.push_back((int32_t)c);
    for (size_t k = 0; k < list.size(); ++k) {
        const size_t c = list[k];
        q[c] = std::max<int64_t>(0, q[c] + bal[c]);
        if (const int64_t r = below(c); r >= 0) { q[r] += q[c]; if (!--donors[r]) list.push_back((int32_t)r); }
    }
    std::vector<int32_t> surface(G, INT32_MIN), ridge(G, 0);
    // grid nodes within `reach` m of the box round two places
    auto over = [&](int64_t ax, int64_t ay, int64_t bx, int64_t by, int64_t reach, auto&& fn) {
        const int u1 = (int)std::max<int64_t>(0, FloorDiv(std::min(ax, bx) - reach - x0, cell)), u2 = (int)std::min<int64_t>(W - 1, FloorDiv(std::max(ax, bx) + reach - x0, cell) + 1);
        const int v1 = (int)std::max<int64_t>(0, FloorDiv(std::min(ay, by) - reach - y0, cell)), v2 = (int)std::min<int64_t>(D - 1, FloorDiv(std::max(ay, by) + reach - y0, cell) + 1);
        for (int v = v1; v <= v2; ++v)
            for (int u = u1; u <= u2; ++u) fn((size_t)v * W + u, x0 + (int64_t)u * cell, y0 + (int64_t)v * cell);
    };
    for (size_t c = 0; c < N; ++c) {
        if (q[c] < qmin) continue;
        const int64_t r = below(c);
        const int64_t T = std::min<int64_t>(350, (int64_t)Isqrt((uint64_t)q[c]) * thick / 1000); // m
        if (T < 10) continue;
        const int64_t cut = T * erode / 1000, half = 150 + 2 * T; // m
        const int64_t ax = s.m.p[c].x, ay = s.m.p[c].y, bx = r >= 0 ? s.m.p[r].x : ax, by = r >= 0 ? s.m.p[r].y : ay;
        const int64_t za = s.h[c], zb = r >= 0 ? std::min<int64_t>(s.h[r], s.h[c]) : za;
        const int64_t vx = bx - ax, vy = by - ay, len2 = std::max<int64_t>(1, vx * vx + vy * vy);
        over(ax, ay, bx, by, half, [&](size_t o, int64_t px, int64_t py) {
            const int64_t at = std::clamp<int64_t>(((px - ax) * vx + (py - ay) * vy) * 1024 / len2, 0, 1024);
            const int64_t dx = px - ax - vx * at / 1024, dy = py - ay - vy * at / 1024;
            const int64_t r2 = (dx * dx + dy * dy) * 1024 / (half * half);
            if (r2 >= 1000) return;
            const int64_t z = za + (zb - za) * at / 1024, bed = std::max<int64_t>(z - cut * 1000, std::min<int64_t>(z, -30000));
            // a flat-bottomed U that rises without limit towards the edge, so there is no step where the reach ends
            // walls are trimmed by no more than the cut and 50 m, so peaks beside a glacier stay
            const int64_t target = std::max<int64_t>(bed + (cut + T) * 1000 * (r2 * r2 / 1024) / (1024 - r2), h[o] - (cut + 50) * 1000);
            if (target < out[o]) out[o] = (int32_t)target;
            if (r2 < 700) surface[o] = std::max(surface[o], (int32_t)(z - cut * 1000 + T * 1000));
        });
        if (r >= 0 && q[r] < qmin) { // the end of a tongue: a ridge just beyond it
            const int64_t top = std::min<int64_t>(60, T / 2) * 1000;
            over(bx, by, bx, by, 550, [&](size_t o, int64_t px, int64_t py) {
                const int64_t dx = px - bx, dy = py - by;
                if (dx * vx + dy * vy < 0) return;
                const int64_t off = std::abs((int64_t)Isqrt((uint64_t)(dx * dx + dy * dy)) - 300);
                if (off < 250) ridge[o] = std::max(ridge[o], (int32_t)(top * (250 - off) / 250));
            });
        }
    }
    for (size_t c = 0; c < G; ++c) {
        if (surface[c] == INT32_MIN) { if (h[c] > 0) out[c] += ridge[c]; }
        else ice[c] = std::max(0, surface[c] - out[c]);
    }
}

inline Layer IceLayer(int cell) {
    Layer l; l.name = "ice200"; l.cell = cell; l.version = 2; l.kind = Kind::Solve; l.scope = Scope::World; l.cpu = Ice;
    l.in = { "height", "rain" };
    l.out = { { "height", "mm" }, { "ice", "mm ice" } };
    l.settings = { { "ela_m", 350 }, { "warm_m", 1500 }, { "cold_at", 3000 }, { "min", 1500 }, { "thick", 1000 }, { "erode", 500 }, { "space", 200 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_ICE_H
