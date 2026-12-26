#ifndef STACK_LAYERS_ICE_H
#define STACK_LAYERS_ICE_H

// (#2516 new stack) Layer 3, simple: glaciers, cold regions only. No time stepping: ice runs down the 200 m river tree
// ("down"), gaining above the snow line and melting below it; where enough arrives, the valley is cut deeper and widened to
// a U, and a low ridge (moraine) is left at the end of each tongue. A SOLVE layer, serial; minima and maxima of stamps and
// sums down a tree, so no result depends on an order. Ground with no ice is left as it was.
#include "layer.h"

namespace stack {

// Inputs: height, rain, down. Settings: ela_m (snow line in the coldest places), warm_m (in warm ones), cold_at (noise value
// from which it gets cold), min (ice flux in node x m of snow surplus from which a glacier counts), thick (permille of
// sqrt(flux), m), erode (cut as permille of the thickness), jitter (the river layer's, for where nodes sit).
// Outputs: height mm, ice mm (thickness).
inline void Ice(const Tile& t) {
    const int W = t.w, D = t.h, cell = t.cell;
    const size_t N = (size_t)W * D;
    const int32_t *h = t.in(0), *rain = t.in(1), *down = t.in(2);
    const int32_t elaCold = t.set[0], elaWarm = t.set[1], coldAt = t.set[2], qmin = t.set[3], thick = t.set[4], erode = t.set[5], jitter = t.set[6];
    int32_t *out = t.out(0), *ice = t.out(1);
    std::copy(h, h + N, out);
    std::vector<int32_t> bal(N);
    bool any = false;
    for (size_t c = 0; c < N; ++c) {
        const int64_t x = (t.i0 + (int64_t)(c % W)) * cell, y = (t.j0 + (int64_t)(c / W)) * cell;
        const int64_t cold = std::clamp<int64_t>(((int64_t)TurnedNoise(x, y, 70000, t.seed + 301, 2) - coldAt) * 1024 / 12000, 0, 1024);
        const int64_t ela = elaWarm + (elaCold - elaWarm) * cold / 1024; // m
        const int64_t over = std::clamp<int64_t>(h[c] / 1000 - ela, -600, 400);
        bal[c] = h[c] <= 0 ? -600 : (int32_t)(over * (over > 0 ? std::clamp(rain[c], 200, 2000) : 1000) / 1000);
        any = any || bal[c] > 0;
    }
    if (!any) return;
    auto below = [&](size_t c) -> int64_t { // the node it drains to, or -1
        if (down[c] < 0) return -1;
        const int x = (int)(c % W) + down[c] % 3 - 1, y = (int)(c / W) + down[c] / 3 - 1;
        return x < 0 || y < 0 || x >= W || y >= D || down[c] == 4 ? -1 : (int64_t)y * W + x;
    };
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
    auto spot = [&](int x, int y, int64_t& px, int64_t& py) {
        int64_t ox, oy; NodeSpot(t.i0 + x, t.j0 + y, cell, jitter, t.seed, ox, oy);
        px = (int64_t)x * cell + ox; py = (int64_t)y * cell + oy;
    };
    std::vector<int32_t> surface(N, INT32_MIN), ridge(N, 0);
    for (size_t c = 0; c < N; ++c) {
        if (q[c] < qmin) continue;
        const int x = (int)(c % W), y = (int)(c / W);
        const int64_t r = below(c);
        const int64_t T = std::min<int64_t>(350, (int64_t)Isqrt((uint64_t)q[c]) * thick / 1000); // m
        if (T < 10) continue;
        const int64_t cut = T * erode / 1000, half = 150 + 2 * T; // m
        int64_t ax, ay, bx, by; spot(x, y, ax, ay);
        bx = ax; by = ay;
        int64_t za = h[c], zb = h[c];
        if (r >= 0) { spot((int)(r % W), (int)(r / W), bx, by); zb = std::min<int64_t>(h[r], h[c]); }
        const int64_t vx = bx - ax, vy = by - ay, len2 = std::max<int64_t>(1, vx * vx + vy * vy);
        const int R = (int)(half / cell) + 2;
        for (int v = std::max(0, y - R); v <= std::min(D - 1, y + R); ++v)
            for (int u = std::max(0, x - R); u <= std::min(W - 1, x + R); ++u) {
                const size_t o = (size_t)v * W + u;
                int64_t px, py; spot(u, v, px, py);
                const int64_t s = std::clamp<int64_t>(((px - ax) * vx + (py - ay) * vy) * 1024 / len2, 0, 1024);
                const int64_t dx = px - ax - vx * s / 1024, dy = py - ay - vy * s / 1024;
                const int64_t r2 = (dx * dx + dy * dy) * 1024 / (half * half);
                if (r2 >= 1000) continue;
                const int64_t z = za + (zb - za) * s / 1024, bed = std::max<int64_t>(z - cut * 1000, std::min<int64_t>(z, -30000));
                // a flat-bottomed U that rises without limit towards the edge, so there is no step where the reach ends
                // walls are trimmed by no more than the cut and 50 m, so peaks beside a glacier stay
                const int64_t target = std::max<int64_t>(bed + (cut + T) * 1000 * (r2 * r2 / 1024) / (1024 - r2), h[o] - (cut + 50) * 1000);
                if (target < out[o]) out[o] = (int32_t)target;
                if (r2 < 700) surface[o] = std::max(surface[o], (int32_t)(z - cut * 1000 + T * 1000));
            }
        if (r >= 0 && q[r] < qmin) { // the end of a tongue: a ridge just beyond it
            const int ex = (int)(r % W), ey = (int)(r / W);
            const int64_t top = std::min<int64_t>(60, T / 2) * 1000;
            for (int v = std::max(0, ey - 3); v <= std::min(D - 1, ey + 3); ++v)
                for (int u = std::max(0, ex - 3); u <= std::min(W - 1, ex + 3); ++u) {
                    int64_t px, py; spot(u, v, px, py);
                    const int64_t dx = px - bx, dy = py - by;
                    if (dx * vx + dy * vy < 0) continue;
                    const int64_t off = std::abs((int64_t)Isqrt((uint64_t)(dx * dx + dy * dy)) - 300);
                    if (off < 250) ridge[(size_t)v * W + u] = std::max(ridge[(size_t)v * W + u], (int32_t)(top * (250 - off) / 250));
                }
        }
    }
    for (size_t c = 0; c < N; ++c) {
        if (surface[c] == INT32_MIN) { if (h[c] > 0) out[c] += ridge[c]; }
        else ice[c] = std::max(0, surface[c] - out[c]);
    }
}

inline Layer IceLayer() {
    Layer l; l.name = "ice200"; l.cell = 200; l.kind = Kind::Solve; l.scope = Scope::World; l.cpu = Ice;
    l.in = { "height", "rain", "down" };
    l.out = { { "height", "mm" }, { "ice", "mm ice" } };
    l.settings = { { "ela_m", 350 }, { "warm_m", 1500 }, { "cold_at", 3000 }, { "min", 1500 }, { "thick", 1000 }, { "erode", 500 }, { "jitter", 400 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_ICE_H
