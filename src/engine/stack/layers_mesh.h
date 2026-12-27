#ifndef STACK_LAYERS_MESH_H
#define STACK_LAYERS_MESH_H

// (#2516 new stack, board 11626) Layer 2 on an IRREGULAR MESH: one point per `space` m cell, anywhere in the cell and then
// pushed apart, joined by the Delaunay triangulation (exact in integers; four points on one circle are decided by their
// global index). Flood, rain, cut, sediment and sideways wear run on its links, so no course has a grid direction. The
// result is written on the layer's grid: the triangles' planes, with the rivers laid in as rounded lines.
// Everything is integer and depends on the point's global index, the seed and the inputs only. SOLVE layer.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include "layers_rivers.h"

namespace stack {

// The irregular mesh for the river solves (boards 11626, 11677): 0 off, 1 layer 2 (200 m), 2 also the 100 m rivers, 3 also
// the 50 m ones, 4 (the default) also the 25 m ones: on the square grid 9 of 10 straight pieces of valley floor ran in one of
// the 8 directions to a neighbour, in real ground 4 to 5 of 10 (board 12367). stacksim --mesh N, or RAYLIBGAME_STACK_MESH=N. Its grid is finer than its points: MeshOut().
inline int& UseMesh() { static int n = [] { const char* v = getenv("RAYLIBGAME_STACK_MESH"); return v ? atoi(v) : 4; }(); return n; }
inline int& MeshOut() { static int c = 100; return c; }

// Points of a rounded (Catmull-Rom) line from node p1 to node p2, p0 before and p3 after it; q = 0 .. n. Integer metres.
inline void RoundedPoint(const std::array<int64_t, 4>& x, const std::array<int64_t, 4>& y, int q, int n, int64_t& ox, int64_t& oy) {
    const int64_t T = 1024, t = (int64_t)q * T / n;
    auto at = [&](const std::array<int64_t, 4>& p) {
        const int64_t num = 2 * p[1] * T * T * T + (p[2] - p[0]) * t * T * T + (2 * p[0] - 5 * p[1] + 4 * p[2] - p[3]) * t * t * T
                          + (-p[0] + 3 * p[1] - 3 * p[2] + p[3]) * t * t * t;
        return FloorDiv(num + T * T * T, 2 * T * T * T);
    };
    ox = at(x); oy = at(y);
}


struct MeshPoint { int64_t x, y; }; // m

// The sign of "d is inside the circle through a, b, c" (a, b, c counterclockwise), never zero for four distinct points:
// the points' lifts are thought raised by ever smaller amounts in the order of their indices.
inline bool InCircle(const MeshPoint* p, int32_t a, int32_t b, int32_t c, int32_t d) {
    const int32_t id[4] = { a, b, c, d };
    const int64_t ax = p[a].x - p[d].x, ay = p[a].y - p[d].y, bx = p[b].x - p[d].x, by = p[b].y - p[d].y, cx = p[c].x - p[d].x, cy = p[c].y - p[d].y;
    const int64_t det = (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay) + (cx * cx + cy * cy) * (ax * by - bx * ay);
    if (det) return det > 0;
    int order[4] = { 0, 1, 2, 3 };
    std::sort(order, order + 4, [&](int i, int j) { return id[i] < id[j]; });
    for (const int i : order) {
        int32_t o[3]; for (int k = 0, n = 0; k < 4; ++k) if (k != i) o[n++] = id[k];
        const int64_t s = (p[o[1]].x - p[o[0]].x) * (p[o[2]].y - p[o[0]].y) - (p[o[2]].x - p[o[0]].x) * (p[o[1]].y - p[o[0]].y);
        if (s) return (i & 1) ? s < 0 : s > 0;
    }
    return false; // all four on one line
}

struct Mesh {
    int W = 0, D = 0, space = 1; int64_t i0 = 0, j0 = 0; // the points' cells: global index of the first, count
    std::vector<MeshPoint> p;                 // row by row, so the index order is the global order
    std::vector<int32_t> first, link;         // neighbours of k: link[first[k] .. first[k + 1])
    std::vector<std::array<int32_t, 3>> tri;  // counterclockwise
};

// The mesh over the cells that cover [x0, x1] x [y0, y1] and two more on every side.
inline Mesh MakeMesh(int64_t x0, int64_t y0, int64_t x1, int64_t y1, int space, uint64_t seed, int threads) {
    Mesh m; m.space = space;
    const int pad = 2, relax = 3, reach = 2, extra = relax * reach;
    m.i0 = FloorDiv(x0, space) - pad; m.j0 = FloorDiv(y0, space) - pad;
    m.W = (int)(FloorDiv(x1, space) + pad + 1 - m.i0); m.D = (int)(FloorDiv(y1, space) + pad + 1 - m.j0);
    // points: anywhere in their cell, then three rounds apart from whatever is nearer than 0.65 of a cell
    const int RW = m.W + 2 * extra, RD = m.D + 2 * extra;
    std::vector<MeshPoint> raw((size_t)RW * RD), next(raw.size());
    for (int y = 0; y < RD; ++y)
        for (int x = 0; x < RW; ++x) {
            const int64_t i = m.i0 - extra + x, j = m.j0 - extra + y;
            const uint32_t h = Hash32(seed ^ 0x6d657368ull ^ ((uint64_t)i * 0x8da6b343u) ^ ((uint64_t)j * 0xd8163841ull << 24) ^ ((uint64_t)space << 48));
            raw[(size_t)y * RW + x] = { i * space + (int64_t)(h & 0xffff) * space / 65536, j * space + (int64_t)(h >> 16) * space / 65536 };
        }
    const int64_t least = (int64_t)space * 65 / 100;
    for (int round = 0; round < relax; ++round) {
        next = raw;
        ParallelCells(raw.size(), threads, [&](size_t k) {
            const int x = (int)(k % RW), y = (int)(k / RW);
            int64_t mx = 0, my = 0;
            for (int dy = -reach; dy <= reach; ++dy)
                for (int dx = -reach; dx <= reach; ++dx) {
                    if ((!dx && !dy) || x + dx < 0 || y + dy < 0 || x + dx >= RW || y + dy >= RD) continue;
                    const MeshPoint& o = raw[k + (ptrdiff_t)dy * RW + dx];
                    const int64_t vx = raw[k].x - o.x, vy = raw[k].y - o.y, d = (int64_t)Isqrt((uint64_t)(vx * vx + vy * vy));
                    if (d >= least) continue;
                    if (!d) { mx += dx < 0 || (!dx && dy < 0) ? least / 2 : -least / 2; continue; }
                    mx += vx * (least - d) / (2 * d); my += vy * (least - d) / (2 * d);
                }
            const int64_t i = (m.i0 - extra + x) * space, j = (m.j0 - extra + y) * space, out = space / 4;
            next[k] = { std::clamp(raw[k].x + mx, i - out, i + space - 1 + out), std::clamp(raw[k].y + my, j - out, j + space - 1 + out) };
        });
        raw.swap(next);
    }
    const size_t N = (size_t)m.W * m.D;
    m.p.resize(N);
    for (int y = 0; y < m.D; ++y)
        for (int x = 0; x < m.W; ++x) m.p[(size_t)y * m.W + x] = raw[(size_t)(y + extra) * RW + x + extra];
    // each point's fan, counterclockwise from its nearest neighbour: the next corner is the one whose circle with the edge
    // holds no other point. A point on the rim of the set gets an open fan.
    const int look = 3, most = 24;
    std::vector<int32_t> fan(N * most);
    std::vector<uint8_t> count(N, 0), closed(N, 0);
    const MeshPoint* p = m.p.data();
    ParallelCells(N, threads, [&](size_t k) {
        const int x = (int)(k % m.W), y = (int)(k / m.W);
        int32_t c[(2 * look + 1) * (2 * look + 1)]; int n = 0;
        for (int dy = -look; dy <= look; ++dy)
            for (int dx = -look; dx <= look; ++dx)
                if ((dx || dy) && x + dx >= 0 && y + dy >= 0 && x + dx < m.W && y + dy < m.D) c[n++] = (int32_t)(k + (ptrdiff_t)dy * m.W + dx);
        int32_t start = -1; int64_t near = INT64_MAX;
        for (int a = 0; a < n; ++a) {
            const int64_t vx = p[c[a]].x - p[k].x, vy = p[c[a]].y - p[k].y, d = vx * vx + vy * vy;
            if (d < near) { near = d; start = c[a]; }
        }
        for (int32_t q = start; q >= 0 && count[k] < most;) {
            fan[k * most + count[k]++] = q;
            const int64_t ex = p[q].x - p[k].x, ey = p[q].y - p[k].y;
            int32_t best = -1;
            for (int a = 0; a < n; ++a) {
                const int32_t s = c[a];
                if (ex * (p[s].y - p[k].y) - ey * (p[s].x - p[k].x) <= 0) continue;
                if (best < 0 || InCircle(p, (int32_t)k, q, best, s)) best = s;
            }
            if (best == start) { closed[k] = 1; break; }
            q = best;
        }
    });
    // links both ways and triangles, from the closed fans (every point inside the covered area has one)
    std::vector<uint64_t> pairs;
    for (size_t k = 0; k < N; ++k) {
        for (int a = 0; a < count[k]; ++a) {
            const int32_t q = fan[k * most + a];
            pairs.push_back((uint64_t)k << 32 | (uint32_t)q); pairs.push_back((uint64_t)q << 32 | (uint32_t)k);
            if (a + 1 == count[k] && !closed[k]) continue;
            const int32_t r = fan[k * most + (a + 1) % count[k]];
            if ((!closed[q] || (int32_t)k < q) && (!closed[r] || (int32_t)k < r) && closed[k]) m.tri.push_back({ (int32_t)k, q, r });
        }
    }
    std::sort(pairs.begin(), pairs.end());
    pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
    m.first.assign(N + 1, 0); m.link.resize(pairs.size());
    for (size_t a = 0; a < pairs.size(); ++a) { ++m.first[(pairs[a] >> 32) + 1]; m.link[a] = (int32_t)(uint32_t)pairs[a]; }
    for (size_t k = 0; k < N; ++k) m.first[k + 1] += m.first[k];
    return m;
}

// One solve on a mesh: SolveRivers on its links. Per point: h (start, becomes the result), up, rain, the rock column, type
// (kFree, kOutside, kOutlet, kFixed) and, for fixed divides, lab (a point drains only to its own label or to the sea, -1).
struct MeshSolve {
    Mesh m;
    int steps = 0, cut = 0, uplift = 0, widen = 0, threads = 1;
    std::vector<int32_t> h, up, rain, sed, lab, rock[kColumnFields];
    std::vector<uint8_t> type;
    std::vector<Inflow> in;
    bool world = false;         // the whole world: only the true sea is an outlet (FindSea)
    std::vector<uint8_t> coast; // a piece: per point 1 where the whole world's coarser run has sea (SpreadSea), or empty
    // results
    size_t reached = 0;
    std::vector<int32_t> fill, rcv;
    std::vector<int64_t> area, flux; // flux: mm over one point's cell
    void Size() {
        const size_t N = m.p.size();
        h.assign(N, 0); up.assign(N, 0); rain.assign(N, 0); sed.assign(N, 0); type.assign(N, kFree);
        for (auto& v : rock) v.assign(N, 0);
    }
};

inline void SolveMesh(MeshSolve& s) {
    const Mesh& m = s.m;
    const size_t N = m.p.size();
    const int space = m.space;
    const int64_t cellArea = (int64_t)space * space;
    Columns col; for (int f = 0; f < kColumnFields; ++f) col.f[f] = s.rock[f].data();
    std::vector<int32_t> &h = s.h, &fill = s.fill, &rcv = s.rcv, &sed = s.sed;
    std::vector<int64_t> &area = s.area, &flux = s.flux;
    fill.assign(N, 0); rcv.assign(N, -1); area.assign(N, 0); flux.assign(N, 0);
    std::vector<int32_t> order(N), fifo(N), to(N); // to: the link to the receiver
    std::vector<uint8_t> seen(N);
    std::vector<int64_t> power(N); // the cut's f in this step
    std::vector<int32_t> feeds(N); // the lowest water that drains to a point
    std::vector<int32_t> len(m.link.size()); // m
    for (size_t k = 0; k < N; ++k)
        for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
            const int64_t vx = m.p[m.link[a]].x - m.p[k].x, vy = m.p[m.link[a]].y - m.p[k].y;
            len[a] = (int32_t)std::max<int64_t>(space / 5, Root40(vx * vx + vy * vy));
        }
    auto outside = [&](size_t k) { return s.type[k] == kOutside; };
    std::vector<uint8_t> sea;
    auto outlet = [&](size_t k) { return s.type[k] == kOutlet || (s.world || !s.coast.empty() ? sea[k] != 0 : h[k] <= 0); };
    auto joins = [&](size_t c, size_t o) { return s.lab.empty() || s.lab[c] == s.lab[o] || s.lab[o] < 0; }; // may c drain to o
    for (int step = 0; step <= s.steps; ++step) {
        if (s.world) FindSea(h.data(), N, cellArea, sea, [&](size_t k) { return s.type[k] == kOutlet; }, [&](size_t k, auto&& visit) { for (int a = m.first[k]; a < m.first[k + 1]; ++a) visit(m.link[a]); });
        else if (!s.coast.empty()) SpreadSea(h.data(), N, s.coast.data(), sea, [&](size_t k, auto&& visit) {
            for (int a = m.first[k]; a < m.first[k + 1]; ++a) if (joins(m.link[a], k) && !outside(m.link[a])) visit(m.link[a]);
        });
        RadixQueue q;
        std::fill(seen.begin(), seen.end(), 0);
        for (size_t k = 0; k < N; ++k) {
            fill[k] = h[k];
            if (outside(k)) seen[k] = 1;
            else if (outlet(k)) { seen[k] = 1; q.push(h[k], (int32_t)k); }
        }
        size_t n = 0, head = 0, tail = 0;
        while (head < tail || !q.empty()) {
            int32_t k;
            if (head < tail && (q.empty() || fill[fifo[head]] <= q.top())) k = fifo[head++];
            else k = q.pop();
            order[n++] = k;
            for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
                const int32_t o = m.link[a];
                if (seen[o] || !joins(o, k)) continue;
                seen[o] = 1;
                if (h[o] <= fill[k] + 1) { fill[o] = fill[k] + 1; fifo[tail++] = o; }
                else { fill[o] = h[o]; q.push(h[o], o); }
            }
        }
        ParallelCells(N, s.threads, [&](size_t k) {
            rcv[k] = -1; area[k] = outside(k) ? 0 : cellArea * s.rain[k] / 1000;
            if (step < s.steps) flux[k] = 0;
            if (outside(k) || outlet(k)) return;
            int64_t best = 0;
            for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
                const int32_t o = m.link[a];
                if (outside(o) || !joins(k, o)) continue;
                const int64_t slope = ((int64_t)fill[k] - fill[o]) * 4096 / len[a];
                if (slope > best) { best = slope; rcv[k] = o; to[k] = a; }
            }
        });
        for (const Inflow& f : s.in) { area[f.node] += f.area; if (step < s.steps) flux[f.node] += f.load * 1000 / cellArea; }
        for (size_t i = n; i-- > 0;) { const int32_t k = order[i]; if (rcv[k] >= 0) area[rcv[k]] += area[k]; }
        s.reached = n;
        if (step == s.steps) break;
        for (size_t i = 0; i < n; ++i) {
            const int32_t k = order[i], r = rcv[k];
            power[k] = 0;
            if (r < 0 || s.type[k] != kFree) continue;
            const int64_t was = h[k] + (int64_t)s.up[k] * s.uplift / 100;
            if (fill[k] > h[k]) { h[k] = (int32_t)std::min<int64_t>(fill[k], was + (fill[k] - h[k]) / 4); continue; }
            const int64_t hard = RockHard(col.at(k), h[k], space);
            const int64_t f = (int64_t)s.cut * (int64_t)Isqrt((uint64_t)area[k]) * (1300 - hard) * 65536 / ((int64_t)1000 * len[to[k]] * 1000);
            power[k] = std::max<int64_t>(1, f);
            const int64_t low = h[r], cut = was > low ? (was * 65536 + f * low) / (65536 + f) : was;
            h[k] = (int32_t)cut;
            flux[k] += was - cut;
        }
        std::fill(feeds.begin(), feeds.end(), INT32_MAX);
        for (size_t i = n; i-- > 0;) {
            const int32_t k = order[i], r = rcv[k];
            if (r < 0) continue;
            const int64_t fall = std::max<int64_t>(0, (int64_t)h[k] - h[r]), carry = fall * (int64_t)Isqrt((uint64_t)(area[k] / cellArea) + 1);
            if (s.type[k] == kFree && flux[k] > carry) { const int64_t drop = Silt(flux[k], carry, fall, power[k], area[k], cellArea, (power[k] ? feeds[k] : fill[k]) - (int64_t)h[k]); h[k] += (int32_t)drop; sed[k] += (int32_t)drop; flux[k] -= drop; }
            flux[r] += flux[k]; feeds[r] = std::min(feeds[r], power[k] ? h[k] : std::max(h[k], fill[k]));
        }
        for (int pass = 0; pass < s.widen; ++pass) {
            const std::vector<int32_t> a0 = h;
            ParallelCells(N, s.threads, [&](size_t k) {
                if (s.type[k] != kFree) return;
                for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
                    const int32_t o = m.link[a];
                    if (area[o] < 4000000 || (!s.lab.empty() && s.lab[o] != s.lab[k])) continue;
                    const int64_t stand = a0[o] + (int64_t)len[a] * RockHard(col.at(k), a0[k], space) / 2; // mm
                    if (stand < h[k]) h[k] = (int32_t)stand;
                }
            });
        }
    }
}

// fn(node index, triangle, weights, their sum) for every node of the grid (from x0, y0 at c m) in or on a triangle.
template <class F>
inline void OverMesh(const Mesh& m, int64_t x0, int64_t y0, int c, int W, int D, F&& fn) {
    for (const auto& tr : m.tri) {
        const MeshPoint &a = m.p[tr[0]], &b = m.p[tr[1]], &d = m.p[tr[2]];
        const int64_t all = (b.x - a.x) * (d.y - a.y) - (d.x - a.x) * (b.y - a.y);
        if (all <= 0) continue;
        const int64_t i1 = std::max<int64_t>(0, FloorDiv(std::min({ a.x, b.x, d.x }) - x0 + c - 1, c)), i2 = std::min<int64_t>(W - 1, FloorDiv(std::max({ a.x, b.x, d.x }) - x0, c));
        const int64_t j1 = std::max<int64_t>(0, FloorDiv(std::min({ a.y, b.y, d.y }) - y0 + c - 1, c)), j2 = std::min<int64_t>(D - 1, FloorDiv(std::max({ a.y, b.y, d.y }) - y0, c));
        for (int64_t j = j1; j <= j2; ++j)
            for (int64_t i = i1; i <= i2; ++i) {
                const int64_t x = x0 + i * c, y = y0 + j * c;
                const int64_t w[3] = { (b.x - x) * (d.y - y) - (d.x - x) * (b.y - y), (d.x - x) * (a.y - y) - (a.x - x) * (d.y - y),
                                       (a.x - x) * (b.y - y) - (b.x - x) * (a.y - y) };
                if (w[0] < 0 || w[1] < 0 || w[2] < 0) continue;
                fn((size_t)j * W + (size_t)i, tr, w, all);
            }
    }
}

// The rivers of `lay` tenths of a km2 and more as rounded lines: fn(point, grid i, grid j, water level there) for the grid
// nodes along each link.
template <class F>
inline void LaidCourses(const MeshSolve& s, int lay, int64_t x0, int64_t y0, int c, int W, int D, F&& fn) {
    const size_t N = s.m.p.size();
    std::vector<int32_t> donor(N, -1); // the largest river into each point
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = s.rcv[k];
        if (r >= 0 && (donor[r] < 0 || s.area[k] > s.area[donor[r]])) donor[r] = (int32_t)k;
    }
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = s.rcv[k];
        if (r < 0 || s.area[k] < (int64_t)lay * 100000) continue;
        const int32_t node[4] = { donor[k] >= 0 ? donor[k] : (int32_t)k, (int32_t)k, r, s.rcv[r] >= 0 ? s.rcv[r] : r };
        std::array<int64_t, 4> x, y;
        for (int a = 0; a < 4; ++a) { x[a] = s.m.p[node[a]].x; y[a] = s.m.p[node[a]].y; }
        const int64_t za = std::max(s.h[k], s.fill[k]), zb = std::max(s.h[r], s.fill[r]);
        const int n = (int)(3 * (std::abs(x[2] - x[1]) + std::abs(y[2] - y[1])) / c) + 1;
        for (int q = 0; q <= n; ++q) {
            int64_t px, py; RoundedPoint(x, y, q, n, px, py);
            const int64_t i = FloorDiv(px - x0 + c / 2, c), j = FloorDiv(py - y0 + c / 2, c);
            if (i < 0 || j < 0 || i >= W || j >= D) continue;
            fn(k, (int)i, (int)j, (int32_t)(za + (zb - za) * q / n));
        }
    }
}

// The solved mesh onto the free nodes of a grid that already holds the start ground: the triangles' planes through the
// corners of the node's own label (and the sea's), then the laid courses. So a node reads only points of its own basin.
// lab: the grid's labels; s.lab holds the points'.
inline void MeshOntoGrid(const MeshSolve& s, int lay, int64_t x0, int64_t y0, int c, int W, int D, const int32_t* lab, const uint8_t* type, int32_t* h, int32_t* sed) {
    OverMesh(s.m, x0, y0, c, W, D, [&](size_t g, const std::array<int32_t, 3>& tr, const int64_t (&w)[3], int64_t) {
        if (type[g] != kFree) return;
        int64_t sum = 0, own = 0, z = 0, d = 0;
        for (int a = 0; a < 3; ++a) {
            const int32_t l = s.lab[tr[a]];
            if (l != lab[g] && l >= 0) continue;
            sum += w[a]; z += s.h[tr[a]] * w[a]; d += s.sed[tr[a]] * w[a];
            if (l == lab[g]) own += w[a];
        }
        if (!own) return;
        h[g] = (int32_t)FloorDiv(z + sum / 2, sum); sed[g] = (int32_t)FloorDiv(d + sum / 2, sum);
    });
    LaidCourses(s, lay, x0, y0, c, W, D, [&](size_t k, int i, int j, int32_t z) {
        const size_t g = (size_t)j * W + i;
        if (type[g] == kFree && s.lab[k] == lab[g]) h[g] = std::min(h[g], z);
    });
}

// Inputs and outputs as Rivers. Settings: steps, cut, uplift, widen as there; space: m between the mesh's points;
// lay: rivers from this many tenths of a km2 are laid in as rounded lines (0: none). area, down and load are the laid
// courses' (elsewhere: one node's area, -1, 0). route 1: area, down and lake of every node, drained once more on the grid.
// keep 1: the solve's change is laid on the ground that came in, not the solved ground itself. drop (with keep; 0: off): m of
// cut at a node from which on it ends no lower than the lowest point round it (or where it lay); from half of that the bound
// comes in, smaller cuts are untouched. Tuning value.
inline void MeshRivers(const Tile& t) {
    const size_t G = (size_t)t.w * t.h;
    const int space = t.set[4], lay = t.set[5], c = t.cell;
    const int64_t x0 = t.i0 * c, y0 = t.j0 * c, x1 = x0 + (int64_t)(t.w - 1) * c, y1 = y0 + (int64_t)(t.h - 1) * c;
    // STACK_MESH_TIME=1: where the layer's time goes
    auto last_ = std::chrono::steady_clock::now();
    auto lap = [&, on = getenv("STACK_MESH_TIME") != nullptr](const char* what) {
        const auto now = std::chrono::steady_clock::now();
        if (on) printf("mesh %d m: %s %.2f s\n", space, what, std::chrono::duration<double>(now - last_).count());
        last_ = now;
    };
    MeshSolve s;
    s.m = MakeMesh(x0, y0, x1, y1, space, t.seed, t.threads);
    lap("points and triangles");
    s.steps = t.set[0]; s.cut = t.set[1]; s.uplift = t.set[2]; s.widen = t.set[3]; s.threads = t.threads; s.world = true;
    s.Size();
    const size_t N = s.m.p.size();
    // the inputs at the points, bilinear
    auto read = [&](size_t f, int64_t x, int64_t y) {
        x = std::clamp(x, x0, x1) - x0; y = std::clamp(y, y0, y1) - y0;
        const int64_t i = std::min<int64_t>(x / c, t.w - 2), j = std::min<int64_t>(y / c, t.h - 2), rx = x - i * c, ry = y - j * c;
        const int32_t* v = t.in(f) + j * t.stride + i;
        return (int32_t)FloorDiv((v[0] * (c - rx) + v[1] * rx) * (c - ry) + (v[t.stride] * (c - rx) + v[t.stride + 1] * rx) * ry + (int64_t)c * c / 2, (int64_t)c * c);
    };
    ParallelCells(N, t.threads, [&](size_t k) {
        const int64_t x = s.m.p[k].x, y = s.m.p[k].y;
        s.h[k] = read(0, x, y); s.up[k] = read(1, x, y); s.rain[k] = read(2, x, y);
        for (int f = 0; f < kColumnFields; ++f) s.rock[f][k] = read(3 + f, x, y);
        if (x <= x0 || y <= y0 || x >= x1 || y >= y1) s.type[k] = kOutlet;
    });
    lap("inputs at the points");
    const std::vector<int32_t> start = t.set[7] ? s.h : std::vector<int32_t>();
    SolveMesh(s);
    lap("solve");
    if (const char* w = getenv("STACK_PROBE")) { // print only: the solved courses of a window
        long long wx0, wy0, wx1, wy1; if (sscanf(w, "%lld,%lld,%lld,%lld", &wx0, &wy0, &wx1, &wy1) == 4)
            for (size_t k = 0; k < N; ++k) {
                const MeshPoint& p = s.m.p[k]; if (p.x < wx0 || p.x > wx1 || p.y < wy0 || p.y > wy1) continue;
                const int32_t r = s.rcv[k];
                printf("PT %d %zu %lld %lld to %lld %lld area %lld h %d was %d fill %d\n", space, k, (long long)p.x, (long long)p.y, r < 0 ? -1LL : (long long)s.m.p[r].x, r < 0 ? -1LL : (long long)s.m.p[r].y, (long long)s.area[k], s.h[k], start.empty() ? 0 : start[k], s.fill[k]);
            }
    }
    // onto the grid: the triangles' planes (the same value on a shared edge from both sides)
    int32_t* gh = t.out(0); int32_t *ga = t.out(1), *gl = t.out(2), *gs = t.out(3), *gload = t.out(4), *gdown = t.out(5);
    std::vector<int32_t> water(G);
    for (size_t g = 0; g < G; ++g) { gh[g] = 0; water[g] = 0; gs[g] = 0; ga[g] = c / 1000; gload[g] = 0; gdown[g] = -1; }
    OverMesh(s.m, x0, y0, c, t.w, t.h, [&](size_t g, const std::array<int32_t, 3>& tr, const int64_t (&w)[3], int64_t all) {
        auto mix = [&](const std::vector<int32_t>& v) { return (int32_t)FloorDiv(v[tr[0]] * w[0] + v[tr[1]] * w[1] + v[tr[2]] * w[2] + all / 2, all); };
        gh[g] = mix(s.h); gs[g] = mix(s.sed); water[g] = mix(s.fill);
    });
    if (t.set[7]) { // only what the solve changed goes onto the ground that came in: read through the points and back, a crest lost a quarter of its fall
        std::vector<int32_t> rise(N); for (size_t k = 0; k < N; ++k) rise[k] = s.h[k] - start[k];
        // The change is one of the ground as the points read it. A node that lies below that reading (the foot of a fall) got the
        // whole cut of the fall on top: seed 7, 25 m, a node at 132 m between points that came down from 155 to 72 ended at 52.
        const int32_t drop = t.set[8] * 1000;
        OverMesh(s.m, x0, y0, c, t.w, t.h, [&](size_t g, const std::array<int32_t, 3>& tr, const int64_t (&w)[3], int64_t all) {
            const int32_t in = t.in(0)[(g / t.w) * t.stride + g % t.w];
            int32_t to = in + (int32_t)FloorDiv(rise[tr[0]] * w[0] + rise[tr[1]] * w[1] + rise[tr[2]] * w[2] + all / 2, all);
            if (drop) { // a fall-sized cut takes the node no deeper than the points round it, unless it lay there already
                int32_t low = INT32_MAX; for (int a = 0; a < 3; ++a) if (w[a] > 0) low = std::min(low, s.h[tr[a]]); // w 0: a shared edge reads the same from both sides
                to = std::max(to, std::min(in, low) - std::max(0, drop - (in - to)));
            }
            gh[g] = to;
        });
    }
    for (size_t g = 0; g < G; ++g) gl[g] = std::max(0, water[g] - gh[g]);
    lap("onto the grid");
    if (!lay) return;
    size_t last = SIZE_MAX, prev = 0; int32_t lastZ = 0; // the link being drawn, its last node and the level there
    LaidCourses(s, lay, x0, y0, c, t.w, t.h, [&](size_t k, int i, int j, int32_t z) {
        const size_t g = (size_t)j * t.w + i;
        gh[g] = std::min(gh[g], z);
        const int32_t area = (int32_t)std::min<int64_t>(s.area[k] / 1000, INT32_MAX);
        const bool more = area >= ga[g];
        ga[g] = std::max(ga[g], area);
        if (more) gload[g] = (int32_t)std::min<int64_t>(s.flux[k] * space * space / 1000, INT32_MAX);
        if (last == k && prev != g) {
            const int dx = i - (int)(prev % t.w), dy = j - (int)(prev / t.w);
            if (std::abs(dx) <= 1 && std::abs(dy) <= 1) gdown[prev] = (dy + 1) * 3 + dx + 1;
            // A course may not pass between two higher nodes: the next run reads the ground between the nodes, and a floor that
            // steps diagonally stood dammed there at every step, a string of hollows (board 12367). The lower of the two goes
            // down to the course.
            if (std::abs(dx) == 1 && std::abs(dy) == 1) {
                const size_t a = prev + (ptrdiff_t)dx, b = prev + (ptrdiff_t)dy * t.w, o = gh[b] < gh[a] ? b : a;
                gh[o] = std::min(gh[o], lastZ);
            }
        }
        last = k; prev = g; lastZ = z;
    });
    lap("laid courses");
    if (!t.set[6]) return;
    // Every node's own drainage, for the finer layers: the finished ground flooded and drained once on the grid, no steps. The
    // ground has its floors by now, so the grid only follows them.
    std::vector<int32_t> ground(gh, gh + G), none(G, 0);
    RiverGrid g; g.W = t.w; g.D = t.h; g.cell = c; g.threads = t.threads; g.i0 = t.i0; g.j0 = t.j0; g.seed = t.seed; g.jitter = 400; g.world = true;
    g.up = none.data(); g.rain = t.in(2); g.h = ground.data(); g.sed = none.data();
    for (int f = 0; f < kColumnFields; ++f) g.rock.f[f] = t.in(3 + f);
    SolveRivers(g);
    for (size_t k = 0; k < G; ++k) {
        ga[k] = (int32_t)std::min<int64_t>(g.area[k] / 1000, INT32_MAX); gl[k] = std::max(0, g.fill[k] - gh[k]);
        gdown[k] = g.rcv[k] < 0 ? -1 : (g.rcv[k] / t.w - (int)(k / t.w) + 1) * 3 + g.rcv[k] % t.w - (int)(k % t.w) + 1;
    }
    lap("drainage of the grid");
}

// A river layer on the mesh under the name of the grid layer it stands for; out: the cell of the grid it writes.
inline Layer MeshLayer(const char* name, int out, int space, int steps, int cut, int uplift, int widen, int lay = 10, int route = 0, int keep = 0, int drop = 0) {
    Layer l = RiversLayer(name, out, steps, cut, uplift, widen);
    l.cpu = MeshRivers; l.version = 109;
    l.settings = { { "steps", steps }, { "cut", cut }, { "uplift", uplift }, { "widen", widen }, { "space", space }, { "lay", lay }, { "route", route }, { "keep", keep }, { "drop", drop } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_MESH_H
