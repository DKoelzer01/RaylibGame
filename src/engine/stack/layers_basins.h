#ifndef STACK_LAYERS_BASINS_H
#define STACK_LAYERS_BASINS_H

// (#2516 new stack, boards 11295, 11297) Layer 4 by whole drainage basins of the parent level, with FIXED DIVIDES and
// LAID-IN COURSES. Every finer node has a basin label from the parent's flow tree; it drains only to a node of the same
// label or to the sea, in one solve of everything as much as in a solve of one basin, so the two are the same calculation.
// Where the finer ground is resampled from the level before, corners of another basin are read from the parent skeleton,
// for the same reason. Before the steps the level's ground is lowered along the parent level's rivers, drawn as rounded
// lines through its nodes.
#include <array>
#include <deque>
#include <functional>
#include "layers_region.h"

namespace stack {

struct Cure { int pinch = 0, jitter = 0, rough = 0; }; // board 11309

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

// A level's flow tree, as the next one reads it: nodes from (i0, j0) of its cell size.
struct Tree {
    int cell = 0, W = 0, D = 0; int64_t i0 = 0, j0 = 0;
    std::vector<int32_t> rcv, level; // receiver (-1: none), water level mm
    std::vector<int64_t> area;       // m2 rain-weighted
};

// fn(x, y, z) along the rounded line of every river link (2 km2 and more) of the tree: x, y in m, z the level there.
template <class F>
inline void Courses(const Tree& t, int fine, const Cure& cure, uint64_t seed, F&& fn) {
    const size_t N = t.rcv.size();
    std::vector<int32_t> donor(N, -1); // the largest river into each node
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = t.rcv[k];
        if (r >= 0 && (donor[r] < 0 || t.area[k] > t.area[donor[r]])) donor[r] = (int32_t)k;
    }
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = t.rcv[k];
        if (r < 0 || t.area[k] < 2000000) continue;
        const int32_t node[4] = { donor[k] >= 0 ? donor[k] : (int32_t)k, (int32_t)k, r, t.rcv[r] >= 0 ? t.rcv[r] : r };
        std::array<int64_t, 4> x, y;
        for (int m = 0; m < 4; ++m) {
            const int64_t i = t.i0 + node[m] % t.W, j = t.j0 + node[m] / t.W;
            int64_t ox, oy; NodeSpot(i, j, t.cell, cure.jitter, seed, ox, oy);
            x[m] = i * t.cell + ox; y[m] = j * t.cell + oy;
        }
        const int n = (int)(3 * (std::abs(x[2] - x[1]) + std::abs(y[2] - y[1])) / fine) + 1;
        for (int q = 0; q <= n; ++q) {
            int64_t px, py; RoundedPoint(x, y, q, n, px, py);
            fn(px, py, (int32_t)(t.level[k] + (int64_t)(t.level[r] - t.level[k]) * q / n), k);
        }
    }
}

struct Parent {
    const Skeleton* s = nullptr;
    std::vector<int32_t> label;          // per skeleton node: its basin's mouth node, -1: sea
};

inline Parent MakeParent(const Skeleton& s) {
    Parent p; p.s = &s;
    const size_t N = s.rcv.size();
    p.label.assign(N, -2);
    std::vector<int32_t> path;
    auto land = [&](int32_t n) { return s.height->v[n] > 0; };
    for (size_t k = 0; k < N; ++k) {
        int32_t a = (int32_t)k; path.clear();
        if (!land(a)) { p.label[a] = -1; continue; }
        while (p.label[a] == -2 && s.rcv[a] >= 0 && land(s.rcv[a])) { path.push_back(a); a = s.rcv[a]; }
        // the basin is named by the sea node the river ends in, or by its last node (the world's edge)
        const int32_t e = p.label[a] != -2 ? p.label[a] : s.rcv[a] >= 0 ? s.rcv[a] : a;
        p.label[a] = e; for (int32_t q : path) p.label[q] = e;
    }
    return p;
}

// The rectangle of skeleton nodes of one basin.
struct Rect4 { int i0, j0, i1, j1; };

struct BasinStats { size_t nodes = 0, cut = 0, pockets = 0; }; // cut: no way to an outlet; pockets: nodes given a neighbour's label

// Solves the basins `take` wants (one of them, or all) inside the rectangle `box` through `levels` and writes their nodes
// into the canvas (of the last level's cell size). labels, when given, receives the label of every canvas node.
inline BasinStats SolveBasins(const Parent& p, const std::function<bool(int32_t)>& take, const Rect4& box, uint64_t seed, const std::vector<Level>& levels,
                              const Cure& cure, int threads, Canvas& out, std::vector<int32_t>* labels = nullptr,
                              std::vector<uint64_t>* trace = nullptr, int32_t tracing = -1) {
    // trace: per level, hashes of basin `tracing`'s labels, starting ground, outlets and final ground (for finding a difference)
    const Skeleton& s = *p.s;
    BasinStats st;
    const int64_t worldX = (int64_t)(s.W - 1) * s.cell, worldY = (int64_t)(s.D - 1) * s.cell;
    // three nodes round the basin: what labels its nodes (courses with their shape, pockets) lies within them in any window
    const int bi0 = std::max(0, box.i0 - 3), bj0 = std::max(0, box.j0 - 3), bi1 = std::min(s.W - 1, box.i1 + 3), bj1 = std::min(s.D - 1, box.j1 + 3);
    // the skeleton's tree cut to the window, for the courses of the first level
    Tree tree; tree.cell = s.cell; tree.i0 = bi0; tree.j0 = bj0; tree.W = bi1 - bi0 + 1; tree.D = bj1 - bj0 + 1;
    for (int j = bj0; j <= bj1; ++j)
        for (int i = bi0; i <= bi1; ++i) {
            const size_t k = (size_t)j * s.W + i;
            const int32_t r = s.rcv[k];
            const int ri = r < 0 ? -1 : r % s.W, rj = r < 0 ? -1 : r / s.W;
            tree.rcv.push_back(r < 0 || ri < bi0 || ri > bi1 || rj < bj0 || rj > bj1 ? -1 : (rj - bj0) * tree.W + (ri - bi0));
            tree.level.push_back(s.level[k]); tree.area.push_back(s.area[k]);
        }
    const Tree skeleton = tree;          // the labels are stamped from it at every level
    std::vector<int32_t> prevH, prevLab; // the level before
    for (size_t ln = 0; ln < levels.size(); ++ln) {
        const Level& L = levels[ln];
        const int c = L.cell;
        const int64_t a = (int64_t)bi0 * s.cell / c, b = (int64_t)bj0 * s.cell / c;
        const int W = (int)((int64_t)bi1 * s.cell / c - a + 1), D = (int)((int64_t)bj1 * s.cell / c - b + 1);
        const size_t N = (size_t)W * D;
        // labels: the nearest skeleton node's, then along the skeleton's courses, so that a basin hangs together
        std::vector<int32_t> lab(N);
        for (int y = 0; y < D; ++y)
            for (int x = 0; x < W; ++x) lab[(size_t)y * W + x] = PieceAt(s, p.label, (a + x) * c, (b + y) * c);
        auto nodeAt = [&](int64_t px, int64_t py) -> ptrdiff_t {
            const int64_t x = FloorDiv(px + c / 2, c) - a, y = FloorDiv(py + c / 2, c) - b;
            return x < 0 || y < 0 || x >= W || y >= D ? -1 : (ptrdiff_t)(y * W + x);
        };
        {
            Courses(skeleton, c, cure, seed, [&](int64_t px, int64_t py, int32_t, size_t k) {
                const ptrdiff_t n = nodeAt(px, py);
                const int32_t own = p.label[(size_t)(bj0 + (int)(k / skeleton.W)) * s.W + bi0 + k % skeleton.W];
                if (n >= 0 && own >= 0 && lab[n] >= 0) lab[n] = own;
            });
        }
        { // pockets with no way out take a neighbour's label (a piece the window cuts may have its way out beyond it)
            std::vector<uint8_t> ok(N, 0);
            std::deque<int32_t> q;
            for (size_t n = 0; n < N; ++n) {
                const int64_t px = (a + (int64_t)(n % W)) * c, py = (b + (int64_t)(n / W)) * c;
                const bool rim = n % W == 0 || n % W == (size_t)W - 1 || n / W == 0 || n / W == (size_t)D - 1;
                if (lab[n] < 0 || rim || px == 0 || py == 0 || px == worldX || py == worldY) { ok[n] = 1; q.push_back((int32_t)n); }
            }
            auto spread = [&](bool relabel) {
                std::deque<int32_t> other;
                while (!q.empty()) {
                    const int32_t n = q.front(); q.pop_front();
                    for (int dy = -1; dy <= 1; ++dy)
                        for (int dx = -1; dx <= 1; ++dx) {
                            const int x = n % W + dx, y = n / W + dy;
                            if (x < 0 || y < 0 || x >= W || y >= D) continue;
                            const size_t o = (size_t)y * W + x;
                            if (ok[o]) continue;
                            if (lab[n] >= 0 && lab[o] != lab[n]) { if (!relabel) continue; lab[o] = lab[n]; ++st.pockets; }
                            else if (lab[n] < 0 && lab[o] < 0) continue;
                            ok[o] = 1; q.push_back((int32_t)o);
                        }
                }
            };
            spread(false);
            for (size_t n = 0; n < N; ++n) if (ok[n] && lab[n] >= 0) q.push_back((int32_t)n);
            spread(true);
        }
        std::vector<uint8_t> type(N, kOutside);
        std::vector<int32_t> h(N), up(N), rain(N), bed(N), thick(N), sed(N, 0);
        // the level before at its node (i, j) as this basin may see it: its own ground, else the skeleton's
        const int pc = ln ? levels[ln - 1].cell : s.cell;
        const int64_t pa = (int64_t)bi0 * s.cell / pc, pb = (int64_t)bj0 * s.cell / pc;
        const int pW = (int)((int64_t)bi1 * s.cell / pc - pa + 1), pD = (int)((int64_t)bj1 * s.cell / pc - pb + 1);
        auto corner = [&](int64_t i, int64_t j, int32_t own) -> int64_t {
            const int64_t x = std::clamp<int64_t>(i - pa, 0, pW - 1), y = std::clamp<int64_t>(j - pb, 0, pD - 1);
            if (ln && own >= 0 && prevLab[(size_t)y * pW + x] == own) return prevH[(size_t)y * pW + x];
            return s.height->sample((pa + x) * pc, (pb + y) * pc);
        };
        auto wanted = [&](size_t n) { return lab[n] >= 0 && take(lab[n]); };
        for (int y = 0; y < D; ++y)
            for (int x = 0; x < W; ++x) {
                const size_t n = (size_t)y * W + x;
                const int64_t px = (a + x) * c, py = (b + y) * c;
                bool mine = wanted(n), shore = false;
                if (!mine && lab[n] < 0)
                    for (int dj = -1; dj <= 1 && !shore; ++dj)
                        for (int di = -1; di <= 1; ++di)
                            if (x + di >= 0 && y + dj >= 0 && x + di < W && y + dj < D && wanted((size_t)(y + dj) * W + x + di)) { shore = true; break; }
                if (!mine && !shore) continue;
                const bool edge = px == 0 || py == 0 || px == worldX || py == worldY;
                type[n] = shore || edge ? kOutlet : kFree;
                up[n] = s.up->sample(px, py); rain[n] = s.rain->sample(px, py); bed[n] = s.bed->sample(px, py); thick[n] = s.thick->sample(px, py);
                const int64_t i = FloorDiv(px, pc), j = FloorDiv(py, pc), rx = px - i * pc, ry = py - j * pc;
                const int64_t z00 = corner(i, j, lab[n]), z10 = corner(i + 1, j, lab[n]), z01 = corner(i, j + 1, lab[n]), z11 = corner(i + 1, j + 1, lab[n]);
                int64_t z = FloorDiv((z00 * (pc - rx) + z10 * rx) * (pc - ry) + (z01 * (pc - rx) + z11 * rx) * ry + (int64_t)pc * pc / 2, (int64_t)pc * pc);
                if (cure.pinch) z -= Pinch(z00, z10, z01, z11, rx, ry, pc);
                h[n] = (int32_t)(shore ? std::min<int64_t>(z, 0) : z);
            }
        if (L.burn)
            Courses(tree, c, cure, seed, [&](int64_t px, int64_t py, int32_t z, size_t k) {
                const ptrdiff_t n = nodeAt(px, py);
                if (n < 0 || type[n] != kFree) return;
                const int64_t i = tree.i0 + (int64_t)(k % tree.W), j = tree.j0 + (int64_t)(k / tree.W);
                const int32_t own = ln ? prevLab[k] : PieceAt(s, p.label, i * tree.cell, j * tree.cell);
                if (own == lab[n]) h[n] = std::min(h[n], z);
            });
        RiverGrid g; g.W = W; g.D = D; g.cell = c; g.i0 = a; g.j0 = b; g.seed = seed; g.threads = threads;
        g.steps = L.steps; g.cut = L.cut; g.uplift = L.uplift; g.widen = L.widen; g.jitter = cure.jitter; g.rough = cure.rough;
        g.up = up.data(); g.rain = rain.data(); g.bed = bed.data(); g.thick = thick.data(); g.h = h.data(); g.sed = sed.data();
        g.type = type.data(); g.lab = lab.data();
        auto mark = [&](auto value) {
            if (!trace) return;
            uint64_t x = 0xcbf29ce484222325ull;
            for (int y = 0; y < D; ++y)
                for (int i = 0; i < W; ++i) {
                    const size_t n = (size_t)y * W + i;
                    if (lab[n] == tracing) x = (x ^ (uint64_t)((b + y) * 1000003 + a + i) ^ ((uint64_t)(uint32_t)value(n) << 32)) * 0x100000001b3ull;
                }
            trace->push_back(x);
        };
        mark([](size_t) { return 0; }); mark([&](size_t n) { return h[n]; }); mark([&](size_t n) { return (int)type[n]; });
        SolveRivers(g);
        mark([&](size_t n) { return h[n]; }); mark([&](size_t n) { return (int)g.fill[n]; });
        st.cut += N - (size_t)std::count(type.begin(), type.end(), (uint8_t)kOutside) - g.reached;
        if (ln + 1 < levels.size()) {
            tree = Tree{ c, W, D, a, b, g.rcv, h, g.area };
            for (size_t n = 0; n < N; ++n) tree.level[n] = type[n] == kOutside ? 0 : std::max(h[n], g.fill[n]);
            prevH = std::move(h); prevLab = std::move(lab);
            continue;
        }
        for (size_t n = 0; n < N; ++n) {
            if (!wanted(n)) continue;
            const int64_t cx = a + (int64_t)(n % W) - out.i0, cy = b + (int64_t)(n / W) - out.j0;
            if (cx < 0 || cy < 0 || cx >= out.W || cy >= out.D) continue;
            const size_t o = (size_t)cy * out.W + cx;
            out.h[o] = h[n];
            out.area[o] = (int32_t)std::min<int64_t>(g.area[n] / 1000, INT32_MAX);
            out.lake[o] = std::max(0, g.fill[n] - h[n]);
            const int32_t r = g.rcv[n];
            out.rcv[o] = r < 0 ? -1 : (int32_t)((b + r / W - out.j0) * out.W + (a + r % W - out.i0));
            if (labels) (*labels)[o] = lab[n];
            ++st.nodes;
        }
    }
    return st;
}

} // namespace stack

#endif // STACK_LAYERS_BASINS_H
