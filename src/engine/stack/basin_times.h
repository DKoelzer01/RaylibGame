#ifndef STACK_BASIN_TIMES_H
#define STACK_BASIN_TIMES_H

// PROBE (probe/basin-times only, board 13985 point 4): how long do the rivers of the basins under a start area take?
// The planet's skeleton (plates400, rivers200) is run; the 20 x 20 km box nearest to the middle with 80 % land and more is the
// start; every basin of the 200 m skeleton that touches it (with `pad` m round it, the margin fine10 reads) is solved whole
// from 200 m to 25 m (rivers100, 50, 25 with fixed divides, SolveBasins). Basins under 4 km2 go together as one task.
#include <numeric>
#include <thread>
#include "layers_basins.h"

namespace stack {

inline void BasinTimes(const Result& r, const Config& cfg, int threads) {
    auto now = [] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    double t0 = now();
    const Skeleton s = ReadSkeleton(r, cfg.seed);
    const Parent p = MakeParent(s);
    const double tParent = now() - t0;
    const double node = (double)s.cell * s.cell * 1e-6;
    std::vector<size_t> land(p.label.size(), 0);
    for (size_t k = 0; k < p.label.size(); ++k) if (p.label[k] >= 0) ++land[p.label[k]];
    const int side = 20000 / s.cell, stepN = 2000 / s.cell;
    int bi = -1, bj = -1; int64_t bestD = INT64_MAX;
    for (int j = 0; j + side < s.D; j += stepN) for (int i = 0; i + side < s.W; i += stepN) {
        const int64_t dx = i + side / 2 - s.W / 2, dy = j + side / 2 - s.D / 2, d = dx * dx + dy * dy;
        if (d >= bestD) continue;
        int dry = 0; for (int y = 0; y < side; ++y) for (int x = 0; x < side; ++x) dry += p.label[(size_t)(j + y) * s.W + i + x] >= 0;
        if (dry * 10 >= side * side * 8) { bestD = d; bi = i; bj = j; }
    }
    if (bi < 0) { printf("BASIN seed %llu: no box with 80 %% land\n", (unsigned long long)cfg.seed); return; }
    printf("BASIN seed %llu threads %d: box at %.0f %.0f km, reading the skeleton %.2f s\n", (unsigned long long)cfg.seed, threads, bi * s.cell / 1000.0, bj * s.cell / 1000.0, tParent);
    std::vector<Level> levels = Layer4Levels(); for (Level& l : levels) l.burn = 1;
    for (const int pad : { 0, 5000 }) {
        const int m = pad / s.cell;
        std::vector<uint8_t> in(p.label.size(), 0);
        for (int j = std::max(0, bj - m); j < std::min(s.D, bj + side + m); ++j) for (int i = std::max(0, bi - m); i < std::min(s.W, bi + side + m); ++i) { const int32_t l = p.label[(size_t)j * s.W + i]; if (l >= 0) in[l] = 1; }
        std::vector<std::vector<int32_t>> task; std::vector<int32_t> small; double km2 = 0; size_t count = 0;
        std::vector<int32_t> ids; for (size_t l = 0; l < in.size(); ++l) if (in[l]) { ids.push_back((int32_t)l); km2 += land[l] * node; ++count; }
        std::sort(ids.begin(), ids.end(), [&](int32_t a, int32_t b) { return land[a] != land[b] ? land[a] > land[b] : a < b; });
        for (const int32_t l : ids) if (land[l] * node >= 4) task.push_back({ l }); else small.push_back(l);
        if (!small.empty()) task.push_back(small);
        auto boxOf = [&](const std::vector<int32_t>& v) { Rect4 q{ INT32_MAX, INT32_MAX, -1, -1 }; for (const int32_t l : v) { const Rect4& a = p.rect[l]; q = { std::min(q.i0, a.i0), std::min(q.j0, a.j0), std::max(q.i1, a.i1), std::max(q.j1, a.j1) }; } return q; };
        const Rect4 all = boxOf(ids); const int per = s.cell / 25;
        auto canvas = [&] { Canvas c; c.cell = 25; c.i0 = all.i0 * per; c.j0 = all.j0 * per; c.W = (all.i1 - all.i0 + 1) * per + 1; c.D = (all.j1 - all.j0 + 1) * per + 1; const size_t N = (size_t)c.W * c.D; c.h.assign(N, 0); c.area = c.lake = c.sed = c.h; c.rcv.assign(N, -1); return c; };
        printf("BASIN pad %d m: %zu basins, %.0f km2 of land (%zu under 4 km2), rectangle %.0f x %.0f km; largest km2:", pad, count, km2, small.size(), (all.i1 - all.i0) * 0.001 * s.cell, (all.j1 - all.j0) * 0.001 * s.cell);
        for (size_t k = 0; k < std::min<size_t>(6, ids.size()); ++k) printf(" %.0f", land[ids[k]] * node);
        printf("\n");
        for (const int refine : { 1, 0 }) {
            Cure cure; cure.refine = refine;
            { // each basin alone on one thread, the largest first
                Canvas out = canvas(); std::vector<double> took(task.size()); std::atomic<size_t> next{ 0 }; std::atomic<size_t> nodes{ 0 };
                t0 = now();
                auto work = [&] { for (size_t n; (n = next.fetch_add(1)) < task.size();) {
                    const double a = now(); std::vector<uint8_t> mine(p.label.size(), 0); for (const int32_t l : task[n]) mine[l] = 1;
                    nodes += SolveBasins(p, [&](int32_t l) { return mine[l] != 0; }, boxOf(task[n]), cfg.seed, levels, cure, 1, out).nodes; took[n] = now() - a; } };
                std::vector<std::thread> team; for (int t = 1; t < threads; ++t) team.emplace_back(work);
                work(); for (auto& t : team) t.join();
                const double wall = now() - t0; double sum = 0; for (double v : took) sum += v;
                printf("BASIN pad %d refine %d apart: wall %.2f s, thread s %.2f, longest %.2f, %zu nodes; largest basins s:", pad, refine, wall, sum, *std::max_element(took.begin(), took.end()), nodes.load());
                for (size_t k = 0; k < std::min<size_t>(5, took.size()); ++k) printf(" %.2f", took[k]);
                printf("; the small ones together %.2f\n", small.empty() ? 0.0 : took.back()); fflush(stdout);
            }
            { // all of them in one solve, all threads
                Canvas out = canvas(); t0 = now();
                const size_t n = SolveBasins(p, [&](int32_t l) { return in[l] != 0; }, all, cfg.seed, levels, cure, threads, out).nodes;
                printf("BASIN pad %d refine %d one solve: wall %.2f s, %zu nodes\n", pad, refine, now() - t0, n); fflush(stdout);
            }
        }
    }
}

} // namespace stack

#endif // STACK_BASIN_TIMES_H
