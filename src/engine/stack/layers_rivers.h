#ifndef STACK_LAYERS_RIVERS_H
#define STACK_LAYERS_RIVERS_H

// (#2516 new stack, S2) Layers 2 and 4, simple: rivers with uplift, one kernel at 200, 100, 50 and 25 m. Each step floods the
// domain from the sea and the world's edge (nodes come out by rising filled height; the filled heights are one set only, and
// nothing below depends on the order among equal ones), routes to the steepest lower neighbour (each slope weighted by a
// hash of the node's global index, so courses do not run in ruled lines), sums the rain down the tree, cuts implicitly (stream power, n = 1, m = 1/2) against the rock, drops
// sediment where the river is overloaded and widens valley floors. A SOLVE layer; the flood and the tree sums are serial.
#include <functional>
#include <queue>
#include "layers_rock.h"

namespace stack {

// Inputs: height, uplift, rain, bed, thick. Settings: steps, cut (K dt, permille), uplift (percent of the field per step),
// widen (passes of sideways wear per step). Outputs: height mm, area (rain-weighted, 1000 m2), lake mm, sediment mm.
inline void Rivers(const Tile& t) {
    const int W = t.w, D = t.h, steps = t.set[0];
    const size_t N = (size_t)W * D;
    const int32_t *h0 = t.in(0), *up = t.in(1), *rain = t.in(2), *bed = t.in(3), *thick = t.in(4);
    int32_t *h = t.out(0), *areaOut = t.out(1), *lake = t.out(2), *sed = t.out(3);
    std::copy(h0, h0 + N, h); // halo 0: the input buffer is the domain
    const int dx[8] = { 1, -1, 0, 0, 1, -1, 1, -1 }, dy[8] = { 0, 0, 1, -1, 1, 1, -1, -1 };
    const int64_t dist[8] = { 1000, 1000, 1000, 1000, 1414, 1414, 1414, 1414 }; // in 1/1000 of a cell
    const int64_t cellArea = (int64_t)t.cell * t.cell;
    std::vector<int32_t> fill(N), rcv(N), order(N), fifo(N);
    std::vector<int64_t> area(N), flux(N);
    std::vector<uint8_t> seen(N);
    auto inside = [&](int x, int y) { return x >= 0 && y >= 0 && x < W && y < D; };
    for (int step = 0; step <= steps; ++step) { // one more flood at the end: water and lakes of the final ground
        // flood
        std::priority_queue<std::pair<int32_t, int32_t>, std::vector<std::pair<int32_t, int32_t>>, std::greater<>> q;
        std::fill(seen.begin(), seen.end(), 0);
        for (int y = 0; y < D; ++y)
            for (int x = 0; x < W; ++x) {
                const size_t c = (size_t)y * W + x;
                if (x == 0 || y == 0 || x == W - 1 || y == D - 1 || h[c] <= 0) { seen[c] = 1; fill[c] = h[c]; q.push({ h[c], (int32_t)c }); }
            }
        // A node no higher than the flood goes into a plain queue, which stays sorted because nodes leave by rising height.
        size_t n = 0, head = 0, tail = 0;
        while (head < tail || !q.empty()) {
            int32_t c;
            if (head < tail && (q.empty() || fill[fifo[head]] <= q.top().first)) c = fifo[head++];
            else { c = q.top().second; q.pop(); }
            order[n++] = c;
            const int x = c % W, y = c / W;
            for (int k = 0; k < 8; ++k) {
                if (!inside(x + dx[k], y + dy[k])) continue;
                const size_t o = (size_t)(y + dy[k]) * W + x + dx[k];
                if (seen[o]) continue;
                seen[o] = 1;
                if (h[o] <= fill[c] + 1) { fill[o] = fill[c] + 1; fifo[tail++] = (int32_t)o; }
                else { fill[o] = h[o]; q.push({ h[o], (int32_t)o }); }
            }
        }
        // receivers, then rain down the tree
        t.par(N, [&](size_t c) {
            const int x = (int)(c % W), y = (int)(c / W);
            int64_t best = 0; rcv[c] = -1;
            area[c] = cellArea * rain[c] / 1000; flux[c] = 0;
            if (x == 0 || y == 0 || x == W - 1 || y == D - 1 || h[c] <= 0) return;
            for (int k = 0; k < 8; ++k) {
                const size_t o = c + (ptrdiff_t)dy[k] * W + dx[k];
                const uint64_t id = ((uint64_t)(t.i0 + x) * 0x9e3779b1u) ^ ((uint64_t)(t.j0 + y) << 32);
                const int64_t s = ((int64_t)fill[c] - fill[o]) * 100000 / dist[k] * (256 + (int64_t)(Hash32(t.seed ^ (id * 8 + k)) & 511));
                if (s > best) { best = s; rcv[c] = (int32_t)o; }
            }
        });
        for (size_t i = N; i-- > 0;) { const int32_t c = order[i]; if (rcv[c] >= 0) area[rcv[c]] += area[c]; }
        if (step == steps) break;
        // uplift and incision, downstream first
        for (size_t i = 0; i < N; ++i) {
            const int32_t c = order[i], r = rcv[c];
            if (r < 0) continue;
            const int64_t u = (int64_t)up[c] * t.set[2] / 100, was = h[c] + u;
            if (fill[c] > h[c]) { h[c] = (int32_t)std::min<int64_t>(fill[c], was + (fill[c] - h[c]) / 4); continue; } // under a lake
            const bool diag = r % W != c % W && r / W != c / W;
            const int64_t hard = RockHard(bed[c], thick[c], h[c]);
            const int64_t f = (int64_t)t.set[1] * (int64_t)Isqrt((uint64_t)area[c]) * (1300 - hard) * 65536 / (1000 * (int64_t)t.cell * (diag ? 1414 : 1000));
            const int64_t low = h[r];
            const int64_t cut = was > low ? (was * 65536 + f * low) / (65536 + f) : was;
            h[c] = (int32_t)cut;
            flux[c] += was - cut; // mm over one node
        }
        // sediment, upstream first: what the river cannot carry stays, without raising the node above where it stood
        for (size_t i = N; i-- > 0;) {
            const int32_t c = order[i], r = rcv[c];
            if (r < 0) continue;
            const int64_t fall = std::max<int64_t>(0, (int64_t)h[c] - h[r]);
            const int64_t carry = fall * (int64_t)Isqrt((uint64_t)(area[c] / cellArea) + 1);
            if (flux[c] > carry) { const int64_t drop = std::min<int64_t>((flux[c] - carry) / 8, 2000); h[c] += (int32_t)drop; sed[c] += (int32_t)drop; flux[c] -= drop; }
            flux[r] += flux[c];
        }
        // sideways wear: ground beside a river is brought down to what its rock can stand above the water, one ring a pass
        for (int pass = 0; pass < t.set[3]; ++pass) {
            std::vector<int32_t> a(h, h + N);
            std::vector<int64_t> wide(area);
            t.par(N, [&](size_t c) {
                const int x = (int)(c % W), y = (int)(c / W);
                if (x == 0 || y == 0 || x == W - 1 || y == D - 1) return;
                for (int k = 0; k < 8; ++k) {
                    const size_t o = c + (ptrdiff_t)dy[k] * W + dx[k];
                    if (wide[o] < 4000000) continue; // 4 km2 and more
                    const int64_t stand = a[o] + dist[k] * t.cell * RockHard(bed[c], thick[c], a[c]) / 2000; // mm
                    if (stand < h[c]) h[c] = (int32_t)stand;
                }
            });
        }
    }
    for (size_t c = 0; c < N; ++c) {
        areaOut[c] = (int32_t)std::min<int64_t>(area[c] / 1000, INT32_MAX);
        lake[c] = std::max(0, fill[c] - h[c]);
    }
}

inline Layer RiversLayer(const char* name, int cell, int steps, int cut, int uplift, int widen) {
    Layer l; l.name = name; l.cell = cell; l.kind = Kind::Solve; l.scope = Scope::World; l.cpu = Rivers;
    l.in = { "height", "uplift", "rain", "bed", "thick" };
    l.out = { { "height", "mm" }, { "area", "1000 m2" }, { "lake", "mm water" }, { "sediment", "mm sediment" } };
    l.version = 3;
    l.settings = { { "steps", steps }, { "cut", cut }, { "uplift", uplift }, { "widen", widen } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_RIVERS_H
