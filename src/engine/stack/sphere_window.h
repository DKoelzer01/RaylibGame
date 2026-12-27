#ifndef STACK_SPHERE_WINDOW_H
#define STACK_SPHERE_WINDOW_H

// (#2516 planet gate 1, step 2) What a window over a corner of the cube costs, on one kernel: the step of slopes10
// (layers_slopes.h, 8 neighbours) on 10 m nodes. A window over a corner is three squares with shared sides, stored one after
// another. Each kind of neighbour access runs the same kernel:
//   flat     one square, neighbours by offset, one link length (what the layer does today)
//   lengths  the same with a length per link from the table of the face
//   table    neighbours and lengths of every node from a table
//   seams    the table only for the nodes on and beside a shared side; inside each square by offset, lengths from the face's
// Measuring only: no layer uses it. A node with fewer neighbours has itself in the free places: no fall, so no effect.
#include <chrono>
#include <cstdio>
#include "sphere_ground.h"

namespace stack {

struct SlopeWindow {
    size_t N = 0; int side = 0, squares = 1, cell = 10;
    std::vector<int32_t> h, area; std::vector<int32_t> rock[kColumnFields];
    std::vector<uint8_t> work;                 // nodes that have all their neighbours in the window
    std::vector<int32_t> nb;                   // 8 a node: 4 straight (opposite ones side by side), 4 diagonal
    std::vector<int32_t> len;                  // 8 a node, permille of the cell
    std::vector<int32_t> seam;                 // the nodes the offsets are wrong for
    std::vector<uint8_t> isSeam;
    Columns columns() const { Columns c; for (int k = 0; k < kColumnFields; ++k) c.f[k] = rock[k].data(); return c; }
};

// The window round corner (n, n, n), K cells along each square, or (flat) one square of side K in the middle of face 0.
inline SlopeWindow MakeWindow(const CubeSphere& s, int K, bool corner, uint64_t seed) {
    SlopeWindow w; w.side = K + 1; w.squares = corner ? 3 : 1; w.cell = s.cell;
    const int S = w.side, n = s.n; const size_t F = (size_t)S * S;
    w.N = F * w.squares;
    auto cube = [&](int q, int a, int b) { if (!corner) return s.cube(0, (n - K) / 2 + a, (n - K) / 2 + b); Cube p; p[q] = n; p[(q + 1) % 3] = n - 2 * a; p[(q + 2) % 3] = n - 2 * b; return p; };
    auto find = [&](const Cube& p) -> int32_t { // the lowest square that has it, -1: outside the window
        if (!corner) { int i, j; if (!s.on(p, 0)) return -1; s.at(p, 0, i, j); i -= (n - K) / 2; j -= (n - K) / 2; return i < 0 || j < 0 || i > K || j > K ? -1 : j * S + i; }
        for (int q = 0; q < 3; ++q) if (p[q] == n) { const int a = (n - p[(q + 1) % 3]) / 2, b = (n - p[(q + 2) % 3]) / 2; return a > K || b > K ? -1 : (int32_t)(q * F) + b * S + a; }
        return -1;
    };
    w.h.assign(w.N, 0); w.area.assign(w.N, 0); w.work.assign(w.N, 0); w.isSeam.assign(w.N, 0); w.nb.assign(w.N * 8, 0); w.len.assign(w.N * 8, 1000);
    for (auto& r : w.rock) r.assign(w.N, 0);
    for (int q = 0; q < w.squares; ++q)
        for (int b = 0; b < S; ++b)
            for (int a = 0; a < S; ++a) {
                const Cube p = cube(q, a, b); const size_t c = q * F + (size_t)b * S + a;
                const Place3 at = s.place(p); const Start g = StartAt(at, s.radius, seed);
                w.h[c] = g.height + Noise3(at, 300, seed + 90) * 4 + Noise3(at, 60, seed + 91); // steep enough to work on
                for (int k = 0; k < kColumnFields; ++k) w.rock[k][c] = g.rock[k];
                if (find(p) != (int32_t)c) continue; // an alias
                CubeSphere::Link l[8]; const int m = s.around(p, l);
                int32_t to[8], far[8]; int st = 0, di = 4; bool whole = true;
                for (int k = 0; k < 8; ++k) { to[k] = (int32_t)c; far[k] = 1000; }
                for (int k = 0; k < m; ++k) {
                    const int32_t o = find(l[k].p); whole = whole && o >= 0;
                    const int at8 = l[k].straight ? st++ : di++;
                    to[at8] = o; far[at8] = (int32_t)(Length(at, s.place(l[k].p)) / s.cell);
                }
                if (!whole) continue;
                // opposite straight neighbours side by side: the pair of the first is the one farthest from it
                if (st == 4) {
                    Place3 pl[4]; int z = 0, best = 1; int64_t most = 0;
                    for (int k = 0; k < m; ++k) if (l[k].straight) pl[z++] = s.place(l[k].p);
                    for (int k = 1; k < 4; ++k) { const int64_t d = Length(pl[0], pl[k]); if (d > most) { most = d; best = k; } }
                    std::swap(to[1], to[best]); std::swap(far[1], far[best]);
                }
                w.work[c] = 1;
                for (int k = 0; k < 8; ++k) { w.nb[c * 8 + k] = to[k]; w.len[c * 8 + k] = far[k]; }
                if (corner && (a <= 1 || b <= 1)) { w.isSeam[c] = 1; w.seam.push_back((int32_t)c); }
            }
    return w;
}

enum class Access { Flat, Lengths, Table, Seams };

// `steps` Jacobi steps over the window's working nodes; returns a hash of the ground.
inline uint64_t SlopeSteps(const SlopeWindow& w, Access how, int steps, const std::vector<int32_t>* sharedLen) {
    const Columns rock = w.columns(); const int S = w.side; const size_t F = (size_t)S * S;
    std::vector<int32_t> a(w.h), b(w.h), stand(w.N);
    const int32_t off[8] = { -1, 1, -S, S, -S - 1, -S + 1, S - 1, S + 1 };
    static const int32_t flat[8] = { 1000, 1000, 1000, 1000, 1414, 1414, 1414, 1414 };
    auto standAt = [&](size_t c, const auto& nb) {
        const int32_t face = std::max(std::abs(a[nb(1)] - a[nb(0)]), std::abs(a[nb(3)] - a[nb(2)]));
        stand[c] = w.cell * (RockHard(rock.at(c), a[c], std::max(w.cell, face / 200)) * 2 - 100);
    };
    auto shed = [&](size_t c, const auto& nb, const auto& len) {
        int32_t d = 0;
        for (int k = 0; k < 8; ++k) {
            const size_t o = nb(k); const int64_t l = len(k);
            const int32_t fall = a[c] - a[o], mine = (int32_t)(stand[c] * l / 1000), its = (int32_t)(stand[o] * l / 1000);
            if (fall > mine) d -= (fall - mine) / (k < 4 ? 24 : 48);
            else if (-fall > its) d += (-fall - its) / (k < 4 ? 24 : 48);
        }
        b[c] = a[c] + d;
    };
    auto byTable = [&](size_t c) { return [&w, c](int k) { return (size_t)w.nb[c * 8 + k]; }; };
    auto lenTable = [&](size_t c) { return [&w, c](int k) { return w.len[c * 8 + k]; }; };
    auto byOffset = [&](size_t c) { return [&off, c](int k) { return (size_t)((int64_t)c + off[k]); }; };
    // the face's lengths: 4 a node, a link seen from its lower end
    const int32_t* sl = sharedLen ? sharedLen->data() : nullptr;
    auto lenFace = [&](size_t c) {
        const int32_t *l = sl + (c % F) * 4, *d = l - 4 * (ptrdiff_t)S;
        const std::array<int32_t, 8> all = { l[-4], l[0], d[1], l[1], d[-2], d[3], l[-1], l[2] };
        return [all](int k) { return all[k]; };
    };
    auto each = [&](const auto& inside, const auto& seam) { // rows of each square; with Seams the first two rows and columns after them
        const bool cut = how == Access::Seams; const int lo = cut ? 2 : 1;
        for (int q = 0; q < w.squares; ++q)
            for (int y = lo; y < S - 1; ++y)
                for (int x = lo; x < S - 1; ++x) inside(q * F + (size_t)y * S + x);
        if (cut) for (const int32_t c : w.seam) seam((size_t)c);
    };
    for (int s = 0; s < steps; ++s) {
        if (how == Access::Table) {
            for (size_t c = 0; c < w.N; ++c) if (w.work[c]) standAt(c, byTable(c));
            for (size_t c = 0; c < w.N; ++c) if (w.work[c]) shed(c, byTable(c), lenTable(c));
        } else {
            each([&](size_t c) { standAt(c, byOffset(c)); }, [&](size_t c) { standAt(c, byTable(c)); });
            if (how == Access::Flat) each([&](size_t c) { shed(c, byOffset(c), [](int k) { return flat[k]; }); }, [](size_t) {});
            else each([&](size_t c) { shed(c, byOffset(c), lenFace(c)); }, [&](size_t c) { shed(c, byTable(c), lenTable(c)); });
        }
        a.swap(b);
    }
    uint64_t hash = 1469598103934665603ull;
    for (size_t c = 0; c < w.N; ++c) if (w.work[c]) hash = (hash ^ (uint32_t)a[c]) * 1099511628211ull;
    return hash;
}

// The lengths of a square's links, 4 a node: to (+1, 0), (0, +1), (+1, +1), and from (+1, 0) to (0, +1); permille of the cell.
// For a node inside a square they come out the same as its row of the table. By symmetry one square serves all three.
inline std::vector<int32_t> SquareLengths(const CubeSphere& s, int K, bool corner) {
    const int S = K + 1, n = s.n; std::vector<int32_t> l((size_t)S * S * 4, 0); std::vector<Place3> p((size_t)S * S);
    for (int b = 0; b < S; ++b) for (int a = 0; a < S; ++a) p[(size_t)b * S + a] = s.place(corner ? Cube{ n, n - 2 * a, n - 2 * b } : s.cube(0, (n - K) / 2 + a, (n - K) / 2 + b));
    for (int b = 0; b < S; ++b)
        for (int a = 0; a < S; ++a) {
            const size_t c = (size_t)b * S + a;
            if (a < K) l[c * 4] = (int32_t)(Length(p[c], p[c + 1]) / s.cell);
            if (b < K) l[c * 4 + 1] = (int32_t)(Length(p[c], p[c + S]) / s.cell);
            if (a < K && b < K) { l[c * 4 + 2] = (int32_t)(Length(p[c], p[c + S + 1]) / s.cell); l[c * 4 + 3] = (int32_t)(Length(p[c + 1], p[c + S]) / s.cell); }
        }
    return l;
}

inline bool WindowCost(int64_t radius, int cells, int K, int steps, int runs) {
    const CubeSphere s(cells, radius);
    const auto now = [] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    printf("window: radius %lld m, cell %d m, %d steps, best of %d, 1 thread\n", (long long)radius, s.cell, steps, runs);
    bool ok = true;
    for (const bool corner : { false, true }) {
        const int k = corner ? K / 2 : K; // the same reach round the middle
        double t = now(); const SlopeWindow w = MakeWindow(s, k, corner, 42); const double build = now() - t;
        t = now(); const std::vector<int32_t> l = SquareLengths(s, k, corner); const double lens = now() - t;
        size_t work = 0; for (const uint8_t v : w.work) work += v;
        printf("window: %s, %zu nodes at work, %zu beside a seam; ground, rock and table made in %.3f s, face lengths in %.3f s; table %.1f MB, seams' part %.2f MB\n", corner ? "corner" : "flat", work, w.seam.size(), build, lens,
               w.N * 64 / 1e6, w.seam.size() * 64 / 1e6);
        uint64_t same = 0;
        const std::pair<Access, const char*> all[] = { { Access::Flat, "flat" }, { Access::Lengths, "lengths" }, { Access::Table, "table" }, { Access::Seams, "seams" } };
        for (const auto& [how, name] : all) {
            if (corner ? how == Access::Lengths : how == Access::Seams) continue; // flat over a corner: the seams left out, for the time only
            double best = 1e9; uint64_t hash = 0;
            for (int r = 0; r < runs; ++r) { t = now(); hash = SlopeSteps(w, how, steps, &l); best = std::min(best, now() - t); }
            printf("window:   %-8s %6.2f ns a node and step, hash %016llx\n", name, best * 1e9 / ((double)(corner && how == Access::Flat ? work - w.seam.size() : work) * steps), (unsigned long long)hash);
            if (how == Access::Flat) continue; // other lengths, another ground
            if (!same) same = hash; else if (same != hash) { printf("window:   DIFFERS\n"); ok = false; }
        }
    }
    return ok;
}

} // namespace stack

#endif // STACK_SPHERE_WINDOW_H
