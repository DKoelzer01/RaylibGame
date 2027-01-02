#ifndef A2_BASINS_H
#define A2_BASINS_H

// (#2516 step A2) Offline prototype of the one-bake, many-pass terrain: passes 3 (rivers again, rock beds, sediment,
// lakes: global over the region, then frozen) and 5a (10 m tiles: valley walls, gullies, channel inside the floor) on a
// square test area. The game never includes this; only a2_basins.cpp (unit-test build) does.
// Every stored value and every decision about a course is whole-number: heights in mm (int32), areas in cells.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <queue>
#include <utility>
#include <vector>

namespace a2 {

constexpr int kDi[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, kDj[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
constexpr int kDist1000[8] = { 1000, 1000, 1000, 1000, 1414, 1414, 1414, 1414 };

// Phase clocks, summed over all threads (measurement only: nothing reads them back into a result).
enum Phase { P3Up, P3Uplift, P3Flood, P3Recv, P3Area, P3Incise, P3Deposit, P3Rock, P3Talus, FzLakes, FzRivers,
             P5Setup, P5Stamp, P5Recv, P5Area, P5Incise, P5Talus, P5Out, kPhases };
inline const char* const kPhaseName[kPhases] = { "3 upsample+inputs", "3 uplift", "3 route: flood", "3 route: receivers", "3 route: area",
    "3 incision (+rock)", "3 deposit", "3 rock lookup", "3 talus", "freeze lakes", "freeze river profiles",
    "5a setup (sample, rock, noise)", "5a stamp courses+lakes", "5a receivers", "5a area", "5a incision", "5a talus", "5a copy out" };
inline std::atomic<int64_t> gPhaseNs[kPhases];
struct Lap {
    std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
    void operator()(Phase p) { const auto n = std::chrono::steady_clock::now(); gPhaseNs[p] += std::chrono::duration_cast<std::chrono::nanoseconds>(n - t).count(); t = n; }
};

inline uint64_t Hash(uint64_t a, uint64_t b = 0, uint64_t c = 0) {
    uint64_t x = a * 0x9E3779B97F4A7C15ull ^ (b + 0x632BE59BD9B4E019ull) * 0xBF58476D1CE4E5B9ull ^ (c + 0x94D049BB133111EBull) * 0xD6E8FEB86659FD93ull;
    x ^= x >> 31; x *= 0xBF58476D1CE4E5B9ull; x ^= x >> 29; x *= 0x94D049BB133111EBull; return x ^ (x >> 32);
}
inline uint64_t HashBytes(const void* p, size_t n, uint64_t h = 1469598103934665603ull) {
    const unsigned char* b = (const unsigned char*)p;
    for (size_t i = 0; i < n; ++i) h = (h ^ b[i]) * 1099511628211ull;
    return h;
}
inline int64_t Isqrt(int64_t v) {
    if (v <= 0) return 0;
    uint64_t x = (uint64_t)v, r = 0, bit = 1ull << 62;
    while (bit > x) bit >>= 2;
    for (; bit; bit >>= 2) { if (x >= r + bit) { x -= r + bit; r = (r >> 1) + bit; } else r >>= 1; }
    return (int64_t)r;
}
// Value noise, -1000..1000, lattice w metres, at whole metres (x, y >= 0); smoothstep between lattice points.
inline int Noise(int x, int y, int w, uint64_t seed) {
    const int i = x / w, j = y / w;
    auto s = [w](int r) { const int64_t t = (int64_t)r * 1024 / w; return t * t * (3 * 1024 - 2 * t) / (1024 * 1024); };
    const int64_t u = s(x % w), v = s(y % w);
    auto at = [&](int a, int b) { return (int64_t)(Hash(seed, a, b) % 2001) - 1000; };
    const int64_t low = at(i, j) * (1024 - u) + at(i + 1, j) * u, high = at(i, j + 1) * (1024 - u) + at(i + 1, j + 1) * u;
    return (int)((low * (1024 - v) + high * v) / (1024 * 1024));
}

// A node grid over the square: n x n nodes, s metres apart; node (i, j) at (i s, j s) m from the south-west corner.
struct Grid {
    int n = 0, s = 0;
    std::vector<int32_t> h; // ground, mm
    size_t cells() const { return (size_t)n * n; }
};

// Catmull-Rom between four values at r/S, whole numbers.
inline int64_t Cubic(int64_t a, int64_t b, int64_t c, int64_t d, int64_t r, int64_t S) {
    if (r == 0) return b;
    const int64_t r2 = r * r, r3 = r2 * r, S2 = S * S, S3 = S2 * S;
    const int64_t v = a * (-r3 + 2 * r2 * S - r * S2) + b * (3 * r3 - 5 * r2 * S + 2 * S3) + c * (-3 * r3 + 4 * r2 * S + r * S2) + d * (r3 - r2 * S);
    return (v + (v >= 0 ? S3 : -S3)) / (2 * S3);
}
// The parent's field at (x, y) metres.
inline int32_t Sample(const Grid& g, const std::vector<int32_t>& f, int x, int y) {
    const int i = x / g.s, j = y / g.s, rx = x % g.s, ry = y % g.s;
    auto at = [&](int a, int b) { return (int64_t)f[(size_t)std::clamp(b, 0, g.n - 1) * g.n + std::clamp(a, 0, g.n - 1)]; };
    int64_t row[4];
    for (int k = 0; k < 4; ++k) row[k] = Cubic(at(i - 1, j + k - 1), at(i, j + k - 1), at(i + 1, j + k - 1), at(i + 2, j + k - 1), rx, g.s);
    return (int32_t)Cubic(row[0], row[1], row[2], row[3], ry, g.s);
}

// The rock at a place and height, from the caller (integers out): erodibility (256 = 1) and the steepest slope it holds
// (rise per 1000 run).
struct Rock { int erod = 256, talus = 700; };

struct Routing {
    std::vector<int32_t> filled, recv; // recv -1: an outlet
    std::vector<int32_t> order;        // outlets first, then ascending filled
    std::vector<int64_t> area;         // cells drained, with what comes in from outside
};

// Priority flood from the square's edge and the sea; every other node gets a lower neighbour (by 1 mm at least). Where
// several are lower, a hash picks one with odds by slope (today's #1884), so courses don't lock to the 8 directions.
inline void Route(const Grid& g, const std::vector<uint8_t>& outlet, const std::vector<int64_t>& inflow, uint64_t seed, Routing& r) {
    const int n = g.n; const size_t N = g.cells(); Lap lap;
    r.filled.assign(N, INT32_MAX); r.recv.assign(N, -1); r.order.clear(); r.order.reserve(N);
    std::vector<int32_t> parent(N, -1);
    std::priority_queue<std::pair<int64_t, int32_t>, std::vector<std::pair<int64_t, int32_t>>, std::greater<std::pair<int64_t, int32_t>>> q;
    for (size_t c = 0; c < N; ++c) if (outlet[c]) { r.filled[c] = g.h[c]; q.push({ g.h[c], (int32_t)c }); }
    while (!q.empty()) {
        const int32_t c = q.top().second; q.pop(); r.order.push_back(c);
        const int i = c % n, j = c / n;
        for (int k = 0; k < 8; ++k) {
            const int a = i + kDi[k], b = j + kDj[k];
            if (a < 0 || b < 0 || a >= n || b >= n) continue;
            const int o = b * n + a;
            if (r.filled[o] != INT32_MAX) continue;
            r.filled[o] = std::max(g.h[o], r.filled[c] + 1); parent[o] = c; q.push({ r.filled[o], o });
        }
    }
    lap(P3Flood);
    for (size_t c = 0; c < N; ++c) {
        if (outlet[c]) continue;
        if (r.filled[c] > g.h[c]) { r.recv[c] = parent[c]; continue; } // in a lake: towards its outlet
        const int i = (int)(c % n), j = (int)(c / n);
        int64_t w[8], sum = 0;
        for (int k = 0; k < 8; ++k) {
            const int a = i + kDi[k], b = j + kDj[k];
            w[k] = 0;
            if (a < 0 || b < 0 || a >= n || b >= n) continue;
            const int64_t drop = (int64_t)r.filled[c] - r.filled[(size_t)b * n + a];
            if (drop > 0) { const int64_t sl = drop * 1000 / kDist1000[k]; w[k] = sl * sl + 1; }
            sum += w[k];
        }
        if (sum <= 0) { r.recv[c] = parent[c]; continue; }
        int64_t pick = (int64_t)(Hash(seed, c) % (uint64_t)sum);
        for (int k = 0; k < 8; ++k) { if (pick < w[k]) { r.recv[c] = (int32_t)c + kDj[k] * n + kDi[k]; break; } pick -= w[k]; }
    }
    lap(P3Recv);
    r.area.assign(N, 1);
    for (size_t c = 0; c < N; ++c) r.area[c] += inflow[c];
    for (size_t k = N; k-- > 0;) { const int c = r.order[k], d = r.recv[c]; if (d >= 0) r.area[d] += r.area[c]; }
    lap(P3Area);
}
inline int Dist1000(int n, int c, int d) { const int dx = std::abs(d % n - c % n), dy = std::abs(d / n - c / n); return dx && dy ? 1414 : 1000; }

// Slope failure, one Jacobi sweep: what stands steeper than its rock holds moves to the lower neighbour. Both ends of a
// pair compute the same amount from the old heights, so nothing depends on the order of cells or tiles.
inline void Talus(int w, int d, int s, const std::vector<int32_t>& h, const std::vector<int32_t>& hold, const std::vector<uint8_t>& fixed, std::vector<int32_t>& out) {
    out = h;
    for (int j = 1; j < d - 1; ++j)
        for (int i = 1; i < w - 1; ++i) {
            const size_t c = (size_t)j * w + i;
            if (fixed[c]) continue;
            int64_t change = 0;
            for (int k = 0; k < 8; ++k) {
                const size_t o = c + (ptrdiff_t)kDj[k] * w + kDi[k];
                const int64_t diff = (int64_t)h[c] - h[o];
                const size_t hi = diff > 0 ? c : o;
                const int64_t over = std::abs(diff) - (int64_t)hold[hi] * s * kDist1000[k] / 1000; // hold: mm per m of run
                if (over > 0) change += diff > 0 ? -(over / 16) : over / 16;
            }
            out[c] = (int32_t)(h[c] + change);
        }
}

struct Pass3Params {
    int steps = 8;
    int uplift = 2000;   // mm a step: the ground rises and the rivers hold their beds (that is what cuts the valleys)
    int kQ16 = 131;      // stream power: F = kQ16/65536 * sqrt(area m2) / distance m
    int talusSweeps = 6;
    int taper = 1000;    // m from the square's edge over which the uplift comes in
    int coast = 30000;   // mm above the sea over which it comes in (else the coast stands up in the grid's steps)
};

// Pass 3 on one level: continues g (and its sediment) by p.steps of uplift, stream power by rock, deposition and slope
// failure. RockFn(cell, height mm) -> Rock.
template <class RockFn>
void Pass3(Grid& g, std::vector<int32_t>& sed, const std::vector<uint8_t>& outlet, const std::vector<int64_t>& inflow, const Pass3Params& p, uint64_t seed, RockFn&& rock, Routing& r) {
    const int n = g.n; const size_t N = g.cells();
    std::vector<int32_t> hold(N), tmp;
    std::vector<int64_t> load(N);
    std::vector<int32_t> floor(N);
    for (int step = 0; step < p.steps; ++step) {
        Lap lap;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const size_t c = (size_t)j * n + i;
                const int edge = std::min({ i, j, n - 1 - i, n - 1 - j }) * g.s;
                if (!outlet[c]) g.h[c] += (int32_t)((int64_t)p.uplift * std::min(edge, p.taper) / p.taper * std::clamp(g.h[c], 0, p.coast) / p.coast);
            }
        lap(P3Uplift);
        Route(g, outlet, inflow, Hash(seed, g.s, step), r);
        lap = Lap();
        std::fill(load.begin(), load.end(), 0);
        for (int c : r.order) { // receivers first: implicit
            const int d = r.recv[c];
            if (d < 0 || r.filled[c] > g.h[c] || g.h[c] <= g.h[d]) continue;
            const Rock rk = rock((size_t)c, g.h[c]);
            const int64_t F = (int64_t)p.kQ16 * Isqrt(r.area[c] * g.s * g.s) * rk.erod / 256 / ((int64_t)g.s * Dist1000(n, c, d) / 1000); // Q16
            const int32_t to = (int32_t)(((int64_t)g.h[c] * 65536 + F * g.h[d]) / (65536 + F));
            load[c] = (int64_t)g.h[c] - to; // mm x cells leaving
            sed[c] = std::max(0, sed[c] - (g.h[c] - to));
            g.h[c] = to;
        }
        lap(P3Incise);
        // Sediment, from the sources down: each cell lets fall a share of what passes, never above a cell that drains to
        // it (so nothing runs uphill).
        std::fill(floor.begin(), floor.end(), INT32_MAX);
        for (size_t k = N; k-- > 0;) {
            const int c = r.order[k], d = r.recv[c];
            if (d < 0) continue;
            int64_t q = load[c];
            int64_t drop = q / std::max<int64_t>(1, r.area[c]);
            const int64_t room = r.filled[c] > g.h[c] ? (int64_t)r.filled[c] - g.h[c] : (int64_t)floor[c] - g.h[c] - 1;
            drop = std::clamp<int64_t>(drop, 0, std::max<int64_t>(0, std::min<int64_t>(room, p.uplift)));
            g.h[c] += (int32_t)drop; sed[c] += (int32_t)drop; q -= drop;
            floor[d] = std::min(floor[d], g.h[c]);
            load[d] += std::max<int64_t>(0, q);
        }
        lap(P3Deposit);
        for (size_t c = 0; c < N; ++c) hold[c] = rock(c, g.h[c]).talus;
        lap(P3Rock);
        for (int t = 0; t < p.talusSweeps; ++t) { Talus(n, n, g.s, g.h, hold, outlet, tmp); g.h.swap(tmp); }
        lap(P3Talus);
    }
    Route(g, outlet, inflow, Hash(seed, g.s, p.steps), r);
}

// ---------------------------------------------------------------------------------------------------- the frozen record

constexpr int32_t kDry = INT32_MIN;
struct Record {
    Grid g;                       // the frozen ground (pass 3)
    std::vector<int32_t> sed, recv;
    std::vector<int64_t> area;
    std::vector<int32_t> water;   // river or lake surface, mm; kDry: none
    std::vector<int32_t> bed;     // under water: the bed, mm
    std::vector<int32_t> width;   // rivers: mm (0: none)
    std::vector<uint8_t> lake;
};

struct WaterParams {
    int64_t riverArea = 1000000;  // m2: a river from here
    int runoffMm = 600;           // mm a year off the land
    int evapMm = 900;             // mm a year off a lake
    int minSlopePpm = 1000;       // no flowing water flatter than 0.1 % (board 10476)
    int freeboard = 300;          // mm: water under the valley floor
};
inline int64_t DischargeLs(int64_t areaM2, int runoffMm) { return areaM2 / 1000 * runoffMm / 31557; } // l/s
inline int64_t WidthMm(int64_t ls) { return std::max<int64_t>(2000, Isqrt(ls * 16000)); } // 4 m x sqrt(m3/s)
// Manning with n = 0.030: the depth (mm) that carries ls through width w at this fall, one calculation for all four.
inline int64_t DepthMm(int64_t ls, int64_t w, int64_t slopePpm) {
    const int64_t sq = Isqrt(std::max<int64_t>(1, slopePpm) * 1000000); // sqrt(S) x 1e6
    const uint64_t q = (uint64_t)((__int128)ls * 3000000000ll / std::max<int64_t>(1, w * sq)); // depth^(5/3), mm
    const unsigned __int128 q3 = (unsigned __int128)q * q * q;
    int64_t lo = 1, hi = 30000;
    while (lo < hi) { const int64_t m = (lo + hi) / 2; const unsigned __int128 m5 = (unsigned __int128)(m * m) * (m * m) * m; if (m5 >= q3) hi = m; else lo = m + 1; }
    return lo;
}
inline int32_t LinkSlopePpm(const Record& rc, int c, int d) {
    return (int32_t)(((int64_t)rc.water[c] - rc.water[d]) * 1000000 / ((int64_t)rc.g.s * Dist1000(rc.g.n, c, d)));
}

// Lakes by water balance and the river profiles. Returns the lakes: (cells, closed?).
inline std::vector<std::pair<int, bool>> Freeze(Record& rc, const Routing& r, const std::vector<uint8_t>& outlet, const WaterParams& w) {
    const Grid& g = rc.g; const int n = g.n; const size_t N = g.cells(); Lap lap;
    rc.recv = r.recv; rc.area = r.area;
    rc.water.assign(N, kDry); rc.bed = g.h; rc.width.assign(N, 0); rc.lake.assign(N, 0);
    std::vector<uint8_t> seen(N, 0);
    std::vector<std::pair<int, bool>> lakes;
    for (size_t s = 0; s < N; ++s) {
        if (seen[s] || outlet[s] || r.filled[s] - g.h[s] < 500) continue;
        std::vector<int> set{ (int)s }; seen[s] = 1;
        int64_t in = r.area[s]; int32_t spill = r.filled[s];
        for (size_t k = 0; k < set.size(); ++k) {
            const int c = set[k], i = c % n, j = c / n;
            in = std::max(in, r.area[c]); spill = std::min(spill, r.filled[c]);
            for (int m = 0; m < 8; ++m) {
                const int a = i + kDi[m], b = j + kDj[m];
                if (a < 0 || b < 0 || a >= n || b >= n) continue;
                const int o = b * n + a;
                if (!seen[o] && !outlet[o] && r.filled[o] - g.h[o] >= 500) { seen[o] = 1; set.push_back(o); }
            }
        }
        if (set.size() < 4) continue;
        const int64_t supports = in * w.runoffMm / w.evapMm; // the lake area the inflow keeps full, in cells
        int32_t level = spill; bool closed = false;
        if ((int64_t)set.size() > supports) {
            std::vector<int32_t> hs; for (int c : set) hs.push_back(g.h[c]);
            std::sort(hs.begin(), hs.end());
            level = hs[(size_t)std::max<int64_t>(0, supports - 1)] + 1; closed = true;
        }
        int wet = 0;
        for (int c : set) if (g.h[c] < level) { rc.lake[c] = 1; rc.water[c] = level; ++wet; }
        lakes.push_back({ wet, closed });
    }
    lap(FzLakes);
    for (int c : r.order) { // downstream first: each river node's level from the one below it
        const int d = r.recv[c];
        if (rc.lake[c] || r.area[c] * g.s * g.s < w.riverArea) continue;
        const int64_t q = DischargeLs(r.area[c] * g.s * g.s, w.runoffMm);
        rc.width[c] = (int32_t)WidthMm(q);
        if (d < 0) { rc.water[c] = g.h[c] - w.freeboard; rc.bed[c] = (int32_t)(rc.water[c] - DepthMm(q, rc.width[c], w.minSlopePpm)); continue; }
        const int64_t run = (int64_t)g.s * Dist1000(n, c, d) / 1000; // m
        const int32_t below = rc.water[d] != kDry ? rc.water[d] : g.h[d] - w.freeboard;
        rc.water[c] = (int32_t)std::max<int64_t>(g.h[c] - w.freeboard, below + run * w.minSlopePpm / 1000);
        rc.bed[c] = (int32_t)(rc.water[c] - DepthMm(q, rc.width[c], ((int64_t)rc.water[c] - below) * 1000 / run));
    }
    lap(FzRivers);
    return lakes;
}

// ------------------------------------------------------------------------------------------------ pass 5a: 10 m tiles

struct Pass5Params {
    int s = 10;          // m
    int iterations = 24;
    int gully = 500;     // mm of cut per iteration where sqrt(area m2) x slope = 100 m
    int sweeps = 1;      // talus sweeps an iteration
    int bend = 1;        // 0: the channel runs straight from record node to record node (to measure the bends' share)
    int apron() const { return iterations * (2 + sweeps) + 8; } // no value travels further than this
};

struct Tile { int i0, j0, w, d; }; // in 10 m nodes
struct TileOut { std::vector<int32_t> h, water; };

struct Seg { int ax, ay, bx, by; int32_t wa, wb, ba, bb; int32_t half; }; // mm along x, y; water and bed at the ends

// The river's course between the record's nodes, bent inside the floor: each node moves by a hash of its own, each
// link's middle point by a hash of the link. A pure function of the record, so every tile draws the same course.
inline std::vector<Seg> Courses(const Record& rc, uint64_t seed, int bend = 1) {
    const Grid& g = rc.g; const int n = g.n;
    auto node = [&](int c, int& x, int& y) {
        const uint64_t h = Hash(seed, c, 77);
        x = (c % n) * g.s * 1000 + bend * ((int)(h % (g.s * 700)) - g.s * 350);
        y = (c / n) * g.s * 1000 + bend * ((int)((h >> 32) % (g.s * 700)) - g.s * 350);
    };
    std::vector<Seg> out;
    for (int c = 0; c < (int)g.cells(); ++c) {
        const int d = rc.recv[c];
        if (d < 0 || !rc.width[c] || rc.water[d] == kDry) continue;
        int ax, ay, bx, by; node(c, ax, ay); node(d, bx, by);
        const uint64_t h = Hash(seed, c, d);
        const int mx = (ax + bx) / 2 + bend * ((int)(h % (g.s * 600)) - g.s * 300), my = (ay + by) / 2 + bend * ((int)((h >> 32) % (g.s * 600)) - g.s * 300);
        const int32_t wm = (int32_t)(((int64_t)rc.water[c] + rc.water[d]) / 2);
        const int32_t db = rc.lake[d] ? rc.water[c] - rc.bed[c] : rc.water[d] - rc.bed[d];
        const int32_t bd = rc.water[d] - db, bm = (int32_t)(((int64_t)rc.bed[c] + bd) / 2), half = rc.width[c] / 2;
        out.push_back({ ax, ay, mx, my, rc.water[c], wm, rc.bed[c], bm, half });
        out.push_back({ mx, my, bx, by, wm, rc.water[d], bm, bd, half });
    }
    return out;
}

// One tile, from the frozen record and the seed alone. RockFn(x m, y m, height mm) -> Rock.
template <class RockFn>
TileOut Pass5(const Record& rc, const std::vector<Seg>& courses, const Tile& t, const Pass5Params& p, uint64_t seed, RockFn&& rock) {
    const int A = p.apron(), W = t.w + 2 * A, D = t.d + 2 * A, last = (rc.g.n - 1) * rc.g.s / p.s;
    const size_t N = (size_t)W * D;
    Lap lap;
    std::vector<int32_t> h(N), water(N, kDry), hold(N), next, recv(N);
    std::vector<uint8_t> fixed(N, 0);
    std::vector<int64_t> area(N, 1), grown(N, 1);
    std::vector<Rock> rk(N);
    auto metres = [&](int a, int b, int& x, int& y) { x = std::clamp(t.i0 - A + a, 0, last) * p.s; y = std::clamp(t.j0 - A + b, 0, last) * p.s; };
    for (int b = 0; b < D; ++b)
        for (int a = 0; a < W; ++a) {
            const size_t c = (size_t)b * W + a; int x, y; metres(a, b, x, y);
            const int32_t base = Sample(rc.g, rc.g.h, x, y);
            rk[c] = rock(x, y, base);
            // Roughness by rock: it breaks up the parent's smooth surface and gives gullies a place to start.
            const int amp = 300 + rk[c].talus; // mm
            h[c] = base + (int32_t)(((int64_t)Noise(x, y, 70, Hash(seed, 1)) * 2 + Noise(x, y, 30, Hash(seed, 2))) * amp / 2000);
        }
    lap(P5Setup);
    // The frozen rivers and lakes: their beds are the boundary condition of the slopes above them.
    const int x0 = std::max(0, t.i0 - A) * p.s * 1000, y0 = std::max(0, t.j0 - A) * p.s * 1000;
    const int x1 = (t.i0 + t.w + A) * p.s * 1000, y1 = (t.j0 + t.d + A) * p.s * 1000;
    for (const Seg& sg : courses) {
        const int reach = std::max(sg.half, p.s * 710) + p.s * 1000;
        if (std::max(sg.ax, sg.bx) + reach < x0 || std::min(sg.ax, sg.bx) - reach > x1 || std::max(sg.ay, sg.by) + reach < y0 || std::min(sg.ay, sg.by) - reach > y1) continue;
        const int step = p.s * 1000;
        const int a0 = std::max(0, (std::min(sg.ax, sg.bx) - reach) / step - (t.i0 - A)), a1 = std::min(W - 1, (std::max(sg.ax, sg.bx) + reach) / step - (t.i0 - A) + 1);
        const int b0 = std::max(0, (std::min(sg.ay, sg.by) - reach) / step - (t.j0 - A)), b1 = std::min(D - 1, (std::max(sg.ay, sg.by) + reach) / step - (t.j0 - A) + 1);
        const int64_t ux = sg.bx - sg.ax, uy = sg.by - sg.ay, len2 = std::max<int64_t>(1, ux * ux + uy * uy);
        for (int b = b0; b <= b1; ++b)
            for (int a = a0; a <= a1; ++a) {
                int x, y; metres(a, b, x, y);
                const int64_t px = (int64_t)x * 1000 - sg.ax, py = (int64_t)y * 1000 - sg.ay;
                const int64_t u = std::clamp<int64_t>((int64_t)((__int128)(px * ux + py * uy) * 65536 / len2), 0, 65536);
                const int64_t dx = px - ux * u / 65536, dy = py - uy * u / 65536, dist = Isqrt(dx * dx + dy * dy);
                const size_t c = (size_t)b * W + a;
                const int32_t level = (int32_t)(sg.wa + (sg.wb - sg.wa) * (int64_t)u / 65536), bed = (int32_t)(sg.ba + (sg.bb - sg.ba) * (int64_t)u / 65536);
                const int32_t half = std::max<int32_t>(sg.half, p.s * 710); // a diagonal course stays joined
                if (dist <= half) { // the channel: a node takes the lowest of the courses over it
                    if (!fixed[c] || bed < h[c]) { h[c] = bed; water[c] = level; fixed[c] = 1; }
                }
            }
    }
    for (int b = 0; b < D; ++b)
        for (int a = 0; a < W; ++a) {
            const size_t c = (size_t)b * W + a; int x, y; metres(a, b, x, y);
            const int i = std::clamp((x + rc.g.s / 2) / rc.g.s, 0, rc.g.n - 1), j = std::clamp((y + rc.g.s / 2) / rc.g.s, 0, rc.g.n - 1);
            const size_t pc = (size_t)j * rc.g.n + i;
            if (rc.lake[pc] && h[c] < rc.water[pc]) { water[c] = rc.water[pc]; fixed[c] = 1; }
        }
    lap(P5Stamp);
    for (int it = 0; it < p.iterations; ++it) {
        for (size_t c = 0; c < N; ++c) hold[c] = rk[c].talus;
        for (int b = 1; b < D - 1; ++b)
            for (int a = 1; a < W - 1; ++a) {
                const size_t c = (size_t)b * W + a;
                int64_t odds[8], sum = 0; int32_t to = -1;
                for (int k = 0; k < 8; ++k) {
                    const size_t o = c + (ptrdiff_t)kDj[k] * W + kDi[k];
                    const int64_t sl = ((int64_t)h[c] - h[o]) * 1000 / kDist1000[k];
                    odds[k] = sl > 0 ? sl * sl : 0;
                    sum += odds[k];
                }
                if (sum > 0) { // by the node's place on the region, so every tile picks the same
                    int x, y; metres(a, b, x, y);
                    int64_t pick = (int64_t)(Hash(seed, x, y) % (uint64_t)sum);
                    for (int k = 0; k < 8; ++k) { if (pick < odds[k]) { to = (int32_t)(c + (ptrdiff_t)kDj[k] * W + kDi[k]); break; } pick -= odds[k]; }
                }
                recv[c] = to;
            }
        lap(P5Recv);
        for (int b = 2; b < D - 2; ++b)
            for (int a = 2; a < W - 2; ++a) {
                const size_t c = (size_t)b * W + a;
                int64_t sum = 1;
                for (int k = 0; k < 8; ++k) { const size_t o = c + (ptrdiff_t)kDj[k] * W + kDi[k]; if (recv[o] == (int32_t)c) sum += area[o]; }
                grown[c] = sum;
            }
        area.swap(grown);
        lap(P5Area);
        next = h;
        for (int b = 2; b < D - 2; ++b)
            for (int a = 2; a < W - 2; ++a) {
                const size_t c = (size_t)b * W + a;
                const int32_t to = recv[c];
                if (to < 0 || fixed[c]) continue;
                const int64_t drop = (int64_t)h[c] - h[to];
                const int64_t power = Isqrt(area[c] * p.s * p.s) * drop / p.s / 1000; // sqrt(area) x slope, m
                next[c] = h[c] - (int32_t)std::min<int64_t>((int64_t)p.gully * power * rk[c].erod / 25600, drop / 2);
            }
        h.swap(next);
        lap(P5Incise);
        for (int s = 0; s < p.sweeps; ++s) { Talus(W, D, p.s, h, hold, fixed, next); h.swap(next); }
        lap(P5Talus);
    }
    TileOut out; out.h.resize((size_t)t.w * t.d); out.water.resize((size_t)t.w * t.d);
    for (int b = 0; b < t.d; ++b)
        for (int a = 0; a < t.w; ++a) { const size_t c = (size_t)(b + A) * W + a + A; out.h[(size_t)b * t.w + a] = h[c]; out.water[(size_t)b * t.w + a] = water[c]; }
    lap(P5Out);
    return out;
}

} // namespace a2

#endif
