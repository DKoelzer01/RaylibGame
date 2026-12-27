#ifndef STACK_SOIL_H
#define STACK_SOIL_H

// (#2516, board 13420) Soil depth: made by weathering, less under more cover (Heimsath et al. 1997); taken by wash (RUSLE, forest
// or thinner plant cover by the rain); and taken or laid by every change of the ground that is not uplift: cut, slides, creep,
// the river. Constants, sources and the check on real squares: notes/terrain/2026-12-27-soil-layer.md. A mean rain of 1000
// permille is taken as 1000 mm a year (a guess). Doubles only in here; before any game use they become tables.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace stack {

struct Soil {
    static constexpr double kDepth = 430.0; // mm
    // years the 10 m pass stands for: its creep setting (1/1024 of the fall to a 10 m neighbour) against 0.005 m2 a year
    static double Years(int creep) { return creep / 1024.0 * 100.0 / 0.005; }
    static double Rock(int32_t mm) { return std::exp(-mm / kDepth); } // 1: bare
    // soil in mm after `years`; change: of the ground without uplift, mm; rain: permille; grad: permille; area: m2 draining through a node `cell` m wide
    static int32_t Step(int32_t soil, int64_t change, int rain, int64_t grad, int64_t area, int cell, double years) {
        const double P = std::max(1, rain), slope = grad / 1000.0, sine = slope / std::sqrt(1 + slope * slope);
        const double make = 1.86 * 0.08 * P / 760.0 * Rock(soil) * years; // mm
        const double R = P < 850 ? 0.0483 * std::pow(P, 1.61) : 587.8 - 1.219 * P + 0.004105 * P * P;
        const double cover = std::clamp((P - 150) / 650.0, 0.0, 1.0);
        static const double at[6] = { 0.45, 0.20, 0.10, 0.042, 0.013, 0.0003 };
        const int k = std::min(4, (int)(cover * 5)); const double C = at[k] * std::pow(at[k + 1] / at[k], cover * 5 - k);
        const double sf = slope < 0.09 ? 10.8 * sine + 0.03 : 16.8 * sine - 0.5;
        const double beta = sine > 0 ? sine / 0.0896 / (3 * std::pow(sine, 0.8) + 0.56) : 0;
        const double length = std::min(120.0, std::max((double)cell, (double)area / cell));
        const double wash = R * 0.04 * std::pow(length / 22.1, beta / (1 + beta)) * sf * C * 0.1 / 1400 * 1000 * years; // mm
        return (int32_t)std::max<int64_t>(0, std::llround(soil + make - wash) + change);
    }

    // (board 13499) THE STILL MAP: the rule of the check on real squares (same note), on ground that is held still: from bare rock,
    // 500 steps of 100 years, weathering less creep over the 4 neighbours less wash by the flow path above the node. No step wears
    // the ground. w x d nodes `cell` m wide, z in mm, rain in mm a year, row by row; the border nodes stay bare. Gives mm.
    static std::vector<int32_t> Still(int w, int d, int cell, const std::vector<int32_t>& z, const std::vector<int32_t>& rain) {
        const size_t N = (size_t)w * d; const double dx = cell, dt = 100;
        const int side[8] = { -1, 1, -w, w, -w - 1, -w + 1, w - 1, w + 1 };
        std::vector<int32_t> order(N); for (size_t k = 0; k < N; ++k) order[k] = (int32_t)k;
        std::stable_sort(order.begin(), order.end(), [&](int32_t a, int32_t b) { return z[a] > z[b]; });
        std::vector<double> above(N, 0), wash(N, 0), H(N, 0), change(N), mob(N), out(N), keep(N); // above: longest way of flow to the node, m
        for (int32_t k : order) {
            const int x = k % w, y = k / w; if (x < 1 || y < 1 || x >= w - 1 || y >= d - 1) continue;
            double best = -1e30, len = 0; int to = 0;
            for (int q = 0; q < 8; ++q) {
                const int o = side[q]; const double l = o == -1 || o == 1 || o == -w || o == w ? 1.0 : 1.414, s = (z[k] - z[k + o]) / 1000.0 / (dx * l);
                if (s > best || (s == best && o > to)) { best = s; to = o; len = l; }
            }
            if (best > 0) above[k + to] = std::max(above[k + to], above[k] + dx * len);
        }
        for (int y = 1; y < d - 1; ++y) for (int x = 1; x < w - 1; ++x) {
            const size_t k = (size_t)y * w + x; const double P = std::max(1, rain[k]);
            const double S = std::hypot((z[k + 1] - z[k - 1]) / 1000.0, (z[k + w] - z[k - w]) / 1000.0) / (2 * dx), sine = std::sin(std::atan(S));
            const double sf = S < 0.09 ? 10.8 * sine + 0.03 : 16.8 * sine - 0.5, beta = sine > 0 ? (sine / 0.0896) / (3 * std::pow(sine, 0.8) + 0.56) : 0;
            const double length = std::pow(std::min(120.0, std::max(dx, above[k] + dx / 2)) / 22.1, beta / (1 + beta));
            const double R = P < 850 ? 0.0483 * std::pow(P, 1.61) : 587.8 - 1.219 * P + 0.004105 * P * P;
            static const double at[6] = { 0.45, 0.20, 0.10, 0.042, 0.013, 0.0003 };
            const double cover = std::clamp((P - 150) / 650.0, 0.0, 1.0); const int c = std::min(4, (int)(cover * 5));
            const double C = at[c] * std::pow(at[c + 1] / at[c], cover * 5 - c);
            wash[k] = R * 0.04 * length * sf * C * 0.1 / 1400; // m of soil a year
        }
        struct Way { int32_t up, down; double q; }; std::vector<Way> ways; ways.reserve(2 * N);
        for (int y = 1; y < d - 1; ++y) for (int x = 1; x < w - 1; ++x) for (int o : { 1, w }) {
            if (o == 1 ? x >= w - 2 : y >= d - 2) continue;
            const int32_t k = y * w + x; const double s = (z[k] - z[k + o]) / 1000.0 / dx, r = 1 - (s / 1.25) * (s / 1.25), f = r <= 0.25 ? 4 : 1 / r;
            const int32_t up = s > 0 ? k : k + o, down = s > 0 ? k + o : k;
            ways.push_back({ up, down, 0.005 * std::min(1.0, std::max(1, rain[up]) / 1000.0) * std::abs(s) * f * dt / dx });
        }
        for (int t = 0; t < 500; ++t) {
            for (size_t k = 0; k < N; ++k) { change[k] = 0; out[k] = 0; mob[k] = 1 - std::exp(-H[k] / (kDepth / 1000)); }
            for (const Way& a : ways) out[a.up] += a.q * mob[a.up];
            for (size_t k = 0; k < N; ++k) keep[k] = out[k] > 0 ? std::min(1.0, H[k] / out[k]) : 1;
            for (const Way& a : ways) { const double m = a.q * mob[a.up] * keep[a.up]; change[a.up] -= m; change[a.down] += m; }
            for (int y = 1; y < d - 1; ++y) for (int x = 1; x < w - 1; ++x) {
                const size_t k = (size_t)y * w + x;
                const double make = 1.86 * 0.08e-3 * std::max(1, rain[k]) / 760 * std::exp(-H[k] / (kDepth / 1000));
                H[k] = std::max(0.0, H[k] + change[k] + dt * (make - wash[k]));
            }
        }
        std::vector<int32_t> mm(N); for (size_t k = 0; k < N; ++k) mm[k] = (int32_t)std::llround(H[k] * 1000);
        return mm;
    }
};

} // namespace stack

#endif // STACK_SOIL_H
