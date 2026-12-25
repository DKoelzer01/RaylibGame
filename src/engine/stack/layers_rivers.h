#ifndef STACK_LAYERS_RIVERS_H
#define STACK_LAYERS_RIVERS_H

// (#2516 new stack, S2) Layers 2 and 4, simple: rivers with uplift, one kernel at 200, 100, 50 and 25 m. Each step floods the
// domain from the sea and the world's edge (nodes come out by rising filled height; the filled heights are one set only, and
// nothing below depends on the order among equal ones), routes to the steepest lower neighbour (each slope weighted by a
// hash of the node's global index, so courses do not run in ruled lines), sums the rain down the tree, cuts implicitly (stream power, n = 1, m = 1/2) against the rock, drops
// sediment where the river is overloaded and widens valley floors. A SOLVE layer; the flood and the tree sums are serial.
#include "layers_rock.h"

namespace stack {

// Where a node sits inside its cell (board 11309): a fixed pseudo-random offset in m from the grid point, up to jitter
// permille of the cell either way. From the cell's size, index and the seed only.
inline void NodeSpot(int64_t i, int64_t j, int cell, int jitter, uint64_t seed, int64_t& ox, int64_t& oy) {
    ox = oy = 0;
    if (!jitter) return;
    const uint32_t h = Hash32(seed ^ 0x51d7348dull ^ ((uint64_t)i * 0x8da6b343u) ^ ((uint64_t)j * 0xd8163841ull << 24) ^ ((uint64_t)cell << 48));
    const int64_t a = (int64_t)cell * jitter / 1000;
    ox = (int64_t)(h & 0xffff) * (2 * a + 1) / 65536 - a; oy = (int64_t)(h >> 16) * (2 * a + 1) / 65536 - a;
}

// A node's part in a solve: inside, not part of it, an outlet (the flood starts there), or fixed ground that drains on.
enum : uint8_t { kFree = 0, kOutside = 1, kOutlet = 2, kFixed = 3 };
struct Inflow { int32_t node; int64_t area, load; }; // m2 rain-weighted, m3 of sediment a step

// One solve over a W x D grid. type == null: the whole domain (its edge and the sea are the outlets). Otherwise a piece:
// outside nodes do not exist, outlet and fixed nodes keep their height, and rivers enter at `in` with their flow and load.
struct RiverGrid {
    int W = 0, D = 0, cell = 1, threads = 1; int64_t i0 = 0, j0 = 0; uint64_t seed = 0;
    int steps = 0, cut = 0, uplift = 0, widen = 0;
    const int32_t *up = nullptr, *rain = nullptr, *bed = nullptr, *thick = nullptr;
    int32_t *h = nullptr, *sed = nullptr;
    const uint8_t* type = nullptr;
    std::vector<Inflow> in;
    // What a river can carry counts in mm over one node, so as a volume it falls with the node's area. 0: as it is (the
    // layers); a cell size in m: the same volume as at that cell size; -1: nothing is dropped. For measuring only.
    int capRef = 0;
    int jitter = 0; // permille of the cell: NodeSpot, used for link length and slope
    int rough = 0;  // small-scale differences in rock hardness (of 1000) and rain (permille), 400 to 1500 m
    // Fixed divides: a label per node, -1 = sea. A node drains only to a node of its own label or to the sea.
    const int32_t* lab = nullptr;
    // results
    size_t reached = 0;            // nodes the last flood got to from an outlet
    std::vector<int32_t> fill, rcv;
    std::vector<int64_t> area, flux; // flux: the last step's load through the node, mm over one node
};

inline void SolveRivers(RiverGrid& g) {
    const int W = g.W, D = g.D, steps = g.steps;
    const size_t N = (size_t)W * D;
    const int32_t *up = g.up, *rain = g.rain, *bed = g.bed, *thick = g.thick;
    int32_t *h = g.h, *sed = g.sed;
    const uint8_t* type = g.type;
    const int dx[8] = { 1, -1, 0, 0, 1, -1, 1, -1 }, dy[8] = { 0, 0, 1, -1, 1, 1, -1, -1 };
    const int64_t dist[8] = { 1000, 1000, 1000, 1000, 1414, 1414, 1414, 1414 }; // in 1/1000 of a cell
    const int64_t cellArea = (int64_t)g.cell * g.cell;
    std::vector<int32_t> order(N), fifo(N);
    g.fill.assign(N, 0); g.rcv.assign(N, -1); g.area.assign(N, 0); g.flux.assign(N, 0);
    std::vector<int32_t> &fill = g.fill, &rcv = g.rcv;
    std::vector<int64_t> &area = g.area, &flux = g.flux;
    std::vector<uint8_t> seen(N);
    std::vector<int32_t> ox, oy, hardAdd, rainAdd;
    if (g.jitter) {
        ox.resize(N); oy.resize(N);
        ParallelCells(N, g.threads, [&](size_t c) {
            int64_t a, b; NodeSpot(g.i0 + (int64_t)(c % W), g.j0 + (int64_t)(c / W), g.cell, g.jitter, g.seed, a, b);
            ox[c] = (int32_t)(a * 1000 / g.cell); oy[c] = (int32_t)(b * 1000 / g.cell); // 1/1000 of a cell
        });
    }
    if (g.rough) {
        hardAdd.resize(N); rainAdd.resize(N);
        ParallelCells(N, g.threads, [&](size_t c) {
            const int64_t px = (g.i0 + (int64_t)(c % W)) * g.cell, py = (g.j0 + (int64_t)(c / W)) * g.cell;
            hardAdd[c] = (int32_t)(((int64_t)Noise(px, py, 1500, g.seed + 20) + Noise(px, py, 500, g.seed + 21) / 2) * g.rough / 32768);
            rainAdd[c] = (int32_t)((int64_t)Noise(px, py, 800, g.seed + 22) * g.rough / 32768);
        });
    }
    // may node c drain to its neighbour o
    auto joins = [&](size_t c, size_t o) { return !g.lab || g.lab[c] == g.lab[o] || g.lab[o] < 0; };
    auto inside = [&](int x, int y) { return x >= 0 && y >= 0 && x < W && y < D; };
    auto outlet = [&](size_t c, int x, int y) { return h[c] <= 0 || (type ? type[c] == kOutlet : x == 0 || y == 0 || x == W - 1 || y == D - 1); };
    auto moves = [&](size_t c) { return !type || type[c] == kFree; };
    for (int step = 0; step <= steps; ++step) { // one more flood at the end: water and lakes of the final ground
        // flood
        RadixQueue q;
        std::fill(seen.begin(), seen.end(), 0);
        for (int y = 0; y < D; ++y)
            for (int x = 0; x < W; ++x) {
                const size_t c = (size_t)y * W + x;
                fill[c] = h[c];
                if (type && type[c] == kOutside) { seen[c] = 1; continue; }
                if (outlet(c, x, y)) { seen[c] = 1; q.push(h[c], (int32_t)c); }
            }
        // A node no higher than the flood goes into a plain queue, which stays sorted because nodes leave by rising height.
        size_t n = 0, head = 0, tail = 0;
        while (head < tail || !q.empty()) {
            int32_t c;
            if (head < tail && (q.empty() || fill[fifo[head]] <= q.top())) c = fifo[head++];
            else c = q.pop();
            order[n++] = c;
            const int x = c % W, y = c / W;
            for (int k = 0; k < 8; ++k) {
                if (!inside(x + dx[k], y + dy[k])) continue;
                const size_t o = (size_t)(y + dy[k]) * W + x + dx[k];
                if (seen[o] || !joins(o, (size_t)c)) continue;
                seen[o] = 1;
                if (h[o] <= fill[c] + 1) { fill[o] = fill[c] + 1; fifo[tail++] = (int32_t)o; }
                else { fill[o] = h[o]; q.push(h[o], (int32_t)o); }
            }
        }
        // receivers, then rain down the tree
        ParallelCells(N, g.threads, [&](size_t c) {
            const int x = (int)(c % W), y = (int)(c / W);
            int64_t best = 0; rcv[c] = -1;
            const bool out = type && type[c] == kOutside;
            area[c] = out ? 0 : cellArea * rain[c] / 1000;
            if (g.rough && !out) area[c] = cellArea * std::max(100, rain[c] + rainAdd[c]) / 1000;
            if (step < steps) flux[c] = 0;
            if (out || outlet(c, x, y)) return;
            for (int k = 0; k < 8; ++k) {
                if (type && (!inside(x + dx[k], y + dy[k]) || type[c + (ptrdiff_t)dy[k] * W + dx[k]] == kOutside)) continue;
                const size_t o = c + (ptrdiff_t)dy[k] * W + dx[k];
                if (!joins(c, o)) continue;
                int64_t len = dist[k];
                if (g.jitter) {
                    const int64_t vx = dx[k] * 1000 + ox[o] - ox[c], vy = dy[k] * 1000 + oy[o] - oy[c];
                    len = std::max<int64_t>(200, (int64_t)Isqrt((uint64_t)(vx * vx + vy * vy)));
                }
                const uint64_t id = ((uint64_t)(g.i0 + x) * 0x9e3779b1u) ^ ((uint64_t)(g.j0 + y) << 32);
                const int64_t s = ((int64_t)fill[c] - fill[o]) * 100000 / len * (256 + (int64_t)(Hash32(g.seed ^ (id * 8 + k)) & 511));
                if (s > best) { best = s; rcv[c] = (int32_t)o; }
            }
        });
        for (const Inflow& f : g.in) { area[f.node] += f.area; if (step < steps) flux[f.node] += f.load * 1000 / cellArea; }
        for (size_t i = n; i-- > 0;) { const int32_t c = order[i]; if (rcv[c] >= 0) area[rcv[c]] += area[c]; }
        g.reached = n;
        if (step == steps) break;
        // uplift and incision, downstream first
        for (size_t i = 0; i < n; ++i) {
            const int32_t c = order[i], r = rcv[c];
            if (r < 0 || !moves(c)) continue;
            const int64_t u = (int64_t)up[c] * g.uplift / 100, was = h[c] + u;
            if (fill[c] > h[c]) { h[c] = (int32_t)std::min<int64_t>(fill[c], was + (fill[c] - h[c]) / 4); continue; } // under a lake
            int64_t len = r % W != c % W && r / W != c / W ? 1414 : 1000;
            if (g.jitter) {
                const int64_t vx = (r % W - c % W) * 1000 + ox[r] - ox[c], vy = (r / W - c / W) * 1000 + oy[r] - oy[c];
                len = std::max<int64_t>(200, (int64_t)Isqrt((uint64_t)(vx * vx + vy * vy)));
            }
            int64_t hard = RockHard(bed[c], thick[c], h[c]);
            if (g.rough) hard = std::clamp<int64_t>(hard + hardAdd[c], 100, 1150);
            const int64_t f = (int64_t)g.cut * (int64_t)Isqrt((uint64_t)area[c]) * (1300 - hard) * 65536 / (1000 * (int64_t)g.cell * (diag ? 1414 : 1000));
            const int64_t low = h[r];
            const int64_t cut = was > low ? (was * 65536 + f * low) / (65536 + f) : was;
            h[c] = (int32_t)cut;
            flux[c] += was - cut; // mm over one node
        }
        // sediment, upstream first: what the river cannot carry stays, without raising the node above where it stood
        for (size_t i = n; i-- > 0;) {
            const int32_t c = order[i], r = rcv[c];
            if (r < 0) continue;
            const int64_t fall = std::max<int64_t>(0, (int64_t)h[c] - h[r]);
            int64_t carry = fall * (int64_t)Isqrt((uint64_t)(area[c] / cellArea) + 1);
            if (g.capRef > 0) carry = carry * g.capRef * g.capRef / cellArea;
            if (g.capRef >= 0 && moves(c) && flux[c] > carry) { const int64_t drop = std::min<int64_t>((flux[c] - carry) / 8, 2000); h[c] += (int32_t)drop; sed[c] += (int32_t)drop; flux[c] -= drop; }
            flux[r] += flux[c];
        }
        // sideways wear: ground beside a river is brought down to what its rock can stand above the water, one ring a pass
        for (int pass = 0; pass < g.widen; ++pass) {
            std::vector<int32_t> a(h, h + N);
            ParallelCells(N, g.threads, [&](size_t c) {
                const int x = (int)(c % W), y = (int)(c / W);
                if (x == 0 || y == 0 || x == W - 1 || y == D - 1 || !moves(c)) return;
                for (int k = 0; k < 8; ++k) {
                    const size_t o = c + (ptrdiff_t)dy[k] * W + dx[k];
                    if (area[o] < 4000000 || (g.lab && g.lab[o] != g.lab[c])) continue; // 4 km2 and more
                    const int64_t stand = a[o] + dist[k] * g.cell * RockHard(bed[c], thick[c], a[c]) / 2000; // mm
                    if (stand < h[c]) h[c] = (int32_t)stand;
                }
            });
        }
    }
}

// Inputs: height, uplift, rain, bed, thick. Settings: steps, cut (K dt, permille), uplift (percent of the field per step),
// widen (passes of sideways wear per step). Outputs: height mm, area (rain-weighted, 1000 m2), lake mm, sediment mm,
// load (sediment through the node in the last step, m3).
inline void Rivers(const Tile& t) {
    const size_t N = (size_t)t.w * t.h;
    RiverGrid g;
    g.W = t.w; g.D = t.h; g.cell = t.cell; g.threads = t.threads; g.i0 = t.i0; g.j0 = t.j0; g.seed = t.seed;
    g.steps = t.set[0]; g.cut = t.set[1]; g.uplift = t.set[2]; g.widen = t.set[3];
    g.jitter = t.set[4]; g.rough = t.set[5];
    g.up = t.in(1); g.rain = t.in(2); g.bed = t.in(3); g.thick = t.in(4);
    g.h = t.out(0); g.sed = t.out(3);
    std::copy(t.in(0), t.in(0) + N, g.h); // halo 0: the input buffer is the domain
    SolveRivers(g);
    for (size_t c = 0; c < N; ++c) {
        t.out(1)[c] = (int32_t)std::min<int64_t>(g.area[c] / 1000, INT32_MAX);
        t.out(2)[c] = std::max(0, g.fill[c] - g.h[c]);
        t.out(4)[c] = (int32_t)std::min<int64_t>(g.flux[c] * t.cell * t.cell / 1000, INT32_MAX);
    }
}

inline Layer RiversLayer(const char* name, int cell, int steps, int cut, int uplift, int widen) {
    Layer l; l.name = name; l.cell = cell; l.kind = Kind::Solve; l.scope = Scope::World; l.cpu = Rivers;
    l.in = { "height", "uplift", "rain", "bed", "thick" };
    l.out = { { "height", "mm" }, { "area", "1000 m2" }, { "lake", "mm water" }, { "sediment", "mm sediment" }, { "load", "m3" } };
    l.version = 4;
    l.settings = { { "steps", steps }, { "cut", cut }, { "uplift", uplift }, { "widen", widen }, { "jitter", 0 }, { "rough", 0 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_RIVERS_H
