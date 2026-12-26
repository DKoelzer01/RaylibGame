#ifndef STACK_LAYERS_MESH_H
#define STACK_LAYERS_MESH_H

// (#2516 new stack, board 11626) Layer 2 on an IRREGULAR MESH: one point per `space` m cell, anywhere in the cell and then
// pushed apart, joined by the Delaunay triangulation (exact in integers; four points on one circle are decided by their
// global index). Flood, rain, cut, sediment and sideways wear run on its links, so no course has a grid direction. The
// result is written on the layer's grid: the triangles' planes, with the rivers laid in as rounded lines.
// Everything is integer and depends on the point's global index, the seed and the inputs only. SOLVE layer.
#include "layers_basins.h"

namespace stack {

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

// Inputs and outputs as Rivers. Settings: steps, cut, uplift, widen as there; space: m between the mesh's points;
// lay: rivers from this many tenths of a km2 are laid in as rounded lines (0: none).
inline void MeshRivers(const Tile& t) {
    const size_t G = (size_t)t.w * t.h;
    const int steps = t.set[0], cutK = t.set[1], upK = t.set[2], widen = t.set[3], space = t.set[4], lay = t.set[5], c = t.cell;
    const int64_t x0 = t.i0 * c, y0 = t.j0 * c, x1 = x0 + (int64_t)(t.w - 1) * c, y1 = y0 + (int64_t)(t.h - 1) * c;
    const Mesh m = MakeMesh(x0, y0, x1, y1, space, t.seed, t.threads);
    const size_t N = m.p.size();
    const int64_t cellArea = (int64_t)space * space;
    // the inputs at the points, bilinear
    auto read = [&](size_t f, int64_t x, int64_t y) {
        x = std::clamp(x, x0, x1) - x0; y = std::clamp(y, y0, y1) - y0;
        const int64_t i = std::min<int64_t>(x / c, t.w - 2), j = std::min<int64_t>(y / c, t.h - 2), rx = x - i * c, ry = y - j * c;
        const int32_t* v = t.in(f) + j * t.stride + i;
        return (int32_t)FloorDiv((v[0] * (c - rx) + v[1] * rx) * (c - ry) + (v[t.stride] * (c - rx) + v[t.stride + 1] * rx) * ry + (int64_t)c * c / 2, (int64_t)c * c);
    };
    std::vector<int32_t> h(N), up(N), rain(N), sed(N, 0), fill(N), rcv(N, -1), order(N), fifo(N);
    std::vector<int32_t> rock[kColumnFields]; for (auto& v : rock) v.resize(N);
    std::vector<uint8_t> out(N, 0), seen(N);
    std::vector<int64_t> area(N), flux(N);
    ParallelCells(N, t.threads, [&](size_t k) {
        const int64_t x = m.p[k].x, y = m.p[k].y;
        h[k] = read(0, x, y); up[k] = read(1, x, y); rain[k] = read(2, x, y);
        for (int f = 0; f < kColumnFields; ++f) rock[f][k] = read(3 + f, x, y);
        out[k] = x <= x0 || y <= y0 || x >= x1 || y >= y1;
    });
    Columns col; for (int f = 0; f < kColumnFields; ++f) col.f[f] = rock[f].data();
    std::vector<int32_t> len(m.link.size()); // m
    for (size_t k = 0; k < N; ++k)
        for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
            const int64_t vx = m.p[m.link[a]].x - m.p[k].x, vy = m.p[m.link[a]].y - m.p[k].y;
            len[a] = (int32_t)std::max<int64_t>(space / 5, Root40(vx * vx + vy * vy));
        }
    auto outlet = [&](size_t k) { return out[k] || h[k] <= 0; };
    std::vector<int32_t> to(N); // the link to the receiver
    for (int step = 0; step <= steps; ++step) { // as SolveRivers, on the links
        RadixQueue q;
        std::fill(seen.begin(), seen.end(), 0);
        for (size_t k = 0; k < N; ++k) { fill[k] = h[k]; if (outlet(k)) { seen[k] = 1; q.push(h[k], (int32_t)k); } }
        size_t n = 0, head = 0, tail = 0;
        while (head < tail || !q.empty()) {
            int32_t k;
            if (head < tail && (q.empty() || fill[fifo[head]] <= q.top())) k = fifo[head++];
            else k = q.pop();
            order[n++] = k;
            for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
                const int32_t o = m.link[a];
                if (seen[o]) continue;
                seen[o] = 1;
                if (h[o] <= fill[k] + 1) { fill[o] = fill[k] + 1; fifo[tail++] = o; }
                else { fill[o] = h[o]; q.push(h[o], o); }
            }
        }
        ParallelCells(N, t.threads, [&](size_t k) {
            rcv[k] = -1; area[k] = cellArea * rain[k] / 1000; flux[k] = 0;
            if (outlet(k)) return;
            int64_t best = 0;
            for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
                const int32_t o = m.link[a];
                const int64_t s = ((int64_t)fill[k] - fill[o]) * 4096 / len[a];
                if (s > best) { best = s; rcv[k] = o; to[k] = a; }
            }
        });
        for (size_t i = n; i-- > 0;) { const int32_t k = order[i]; if (rcv[k] >= 0) area[rcv[k]] += area[k]; }
        if (step == steps) break;
        for (size_t i = 0; i < n; ++i) {
            const int32_t k = order[i], r = rcv[k];
            if (r < 0) continue;
            const int64_t was = h[k] + (int64_t)up[k] * upK / 100;
            if (fill[k] > h[k]) { h[k] = (int32_t)std::min<int64_t>(fill[k], was + (fill[k] - h[k]) / 4); continue; }
            const int64_t hard = RockHard(col.at(k), h[k], space);
            const int64_t f = (int64_t)cutK * (int64_t)Isqrt((uint64_t)area[k]) * (1300 - hard) * 65536 / ((int64_t)1000 * len[to[k]] * 1000);
            const int64_t low = h[r], cut = was > low ? (was * 65536 + f * low) / (65536 + f) : was;
            h[k] = (int32_t)cut;
            flux[k] += was - cut;
        }
        for (size_t i = n; i-- > 0;) {
            const int32_t k = order[i], r = rcv[k];
            if (r < 0) continue;
            const int64_t carry = std::max<int64_t>(0, (int64_t)h[k] - h[r]) * (int64_t)Isqrt((uint64_t)(area[k] / cellArea) + 1);
            if (flux[k] > carry) { const int64_t drop = std::min<int64_t>((flux[k] - carry) / 8, 2000); h[k] += (int32_t)drop; sed[k] += (int32_t)drop; flux[k] -= drop; }
            flux[r] += flux[k];
        }
        for (int pass = 0; pass < widen; ++pass) {
            const std::vector<int32_t> a0 = h;
            ParallelCells(N, t.threads, [&](size_t k) {
                if (out[k]) return;
                for (int a = m.first[k]; a < m.first[k + 1]; ++a) {
                    const int32_t o = m.link[a];
                    if (area[o] < 4000000) continue;
                    const int64_t stand = a0[o] + (int64_t)len[a] * RockHard(col.at(k), a0[k], space) / 2; // mm
                    if (stand < h[k]) h[k] = (int32_t)stand;
                }
            });
        }
    }
    // onto the grid: the triangles' planes (the same value on a shared edge from both sides)
    int32_t* gh = t.out(0); int32_t *ga = t.out(1), *gl = t.out(2), *gs = t.out(3);
    std::vector<int32_t> water(G);
    for (size_t g = 0; g < G; ++g) { gh[g] = 0; water[g] = 0; gs[g] = 0; ga[g] = c / 1000; t.out(4)[g] = 0; t.out(5)[g] = -1; }
    for (const auto& tr : m.tri) {
        const MeshPoint &a = m.p[tr[0]], &b = m.p[tr[1]], &d = m.p[tr[2]];
        const int64_t all = (b.x - a.x) * (d.y - a.y) - (d.x - a.x) * (b.y - a.y);
        if (all <= 0) continue;
        const int64_t i1 = std::max<int64_t>(0, FloorDiv(std::min({ a.x, b.x, d.x }) - x0 + c - 1, c)), i2 = std::min<int64_t>(t.w - 1, FloorDiv(std::max({ a.x, b.x, d.x }) - x0, c));
        const int64_t j1 = std::max<int64_t>(0, FloorDiv(std::min({ a.y, b.y, d.y }) - y0 + c - 1, c)), j2 = std::min<int64_t>(t.h - 1, FloorDiv(std::max({ a.y, b.y, d.y }) - y0, c));
        for (int64_t j = j1; j <= j2; ++j)
            for (int64_t i = i1; i <= i2; ++i) {
                const int64_t x = x0 + i * c, y = y0 + j * c;
                const int64_t wa = (b.x - x) * (d.y - y) - (d.x - x) * (b.y - y), wb = (d.x - x) * (a.y - y) - (a.x - x) * (d.y - y), wd = all - wa - wb;
                if (wa < 0 || wb < 0 || wd < 0) continue;
                const size_t g = (size_t)j * t.w + i;
                auto mix = [&](const std::vector<int32_t>& v) { return (int32_t)FloorDiv(v[tr[0]] * wa + v[tr[1]] * wb + v[tr[2]] * wd + all / 2, all); };
                gh[g] = mix(h); gs[g] = mix(sed); water[g] = mix(fill);
            }
    }
    for (size_t g = 0; g < G; ++g) gl[g] = std::max(0, water[g] - gh[g]);
    if (!lay) return;
    std::vector<int32_t> donor(N, -1); // the largest river into each point
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = rcv[k];
        if (r >= 0 && (donor[r] < 0 || area[k] > area[donor[r]])) donor[r] = (int32_t)k;
    }
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = rcv[k];
        if (r < 0 || area[k] < (int64_t)lay * 100000) continue;
        const int32_t node[4] = { donor[k] >= 0 ? donor[k] : (int32_t)k, (int32_t)k, r, rcv[r] >= 0 ? rcv[r] : r };
        std::array<int64_t, 4> x, y;
        for (int a = 0; a < 4; ++a) { x[a] = m.p[node[a]].x; y[a] = m.p[node[a]].y; }
        const int64_t za = std::max(h[k], fill[k]), zb = std::max(h[r], fill[r]);
        const int n = (int)(3 * (std::abs(x[2] - x[1]) + std::abs(y[2] - y[1])) / c) + 1;
        for (int q = 0; q <= n; ++q) {
            int64_t px, py; RoundedPoint(x, y, q, n, px, py);
            const int64_t i = FloorDiv(px - x0 + c / 2, c), j = FloorDiv(py - y0 + c / 2, c);
            if (i < 0 || j < 0 || i >= t.w || j >= t.h) continue;
            const size_t g = (size_t)j * t.w + i;
            gh[g] = std::min(gh[g], (int32_t)(za + (zb - za) * q / n));
            ga[g] = std::max(ga[g], (int32_t)std::min<int64_t>(area[k] / 1000, INT32_MAX));
        }
    }
}

// A river layer on the mesh under the name of the grid layer it stands for; out: the cell of the grid it writes.
inline Layer MeshLayer(const char* name, int out, int space, int steps, int cut, int uplift, int widen) {
    Layer l = RiversLayer(name, out, steps, cut, uplift, widen);
    l.cpu = MeshRivers; l.version = 101;
    l.settings = { { "steps", steps }, { "cut", cut }, { "uplift", uplift }, { "widen", widen }, { "space", space }, { "lay", 10 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_MESH_H
