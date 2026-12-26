#ifndef STACK_RULERS_H
#define STACK_RULERS_H

// (#2516 new stack) Rulers for the grid pattern, on a finished thin stack: which way the slopes face, which way the ridge
// lines run, and how long the rivers stay straight. Measurement only (floats are fine here).
#include <cmath>
#include <cstdio>
#include "layers_basins.h"

namespace stack {

// A histogram of angles in 5 degree bins over `period` degrees: the largest bin against the mean, the bins above 1.3 x, and
// for each multiple of 45 degrees how far it stands above the two bins on either side of it.
inline void Peaks(const char* what, const std::vector<double>& h, int period) {
    const int B = (int)h.size();
    double sum = 0; for (double v : h) sum += v;
    const double mean = std::max(1e-9, sum / B);
    int top = 0; for (int b = 1; b < B; ++b) if (h[b] > h[top]) top = b;
    printf("ruler %s: n %.0f, max %.2f x mean at %d deg; above 1.3:", what, sum, h[top] / mean, top * 5);
    for (int b = 0; b < B; ++b) if (h[b] > 1.3 * mean) printf(" %d:%.2f", b * 5, h[b] / mean);
    printf("; at 45s against neighbours %%:");
    for (int a = 0; a < period; a += 45) {
        const int b = a / 5;
        const double near = (h[(b + B - 2) % B] + h[(b + B - 1) % B] + h[(b + 1) % B] + h[(b + 2) % B]) / 4;
        printf(" %+.0f", 100.0 * (h[b] / std::max(1e-9, near) - 1));
    }
    printf("\n");
}

// Which way downhill points, for every node of the box steeper than 10 degrees, from a plane fitted to the square of
// (2r + 1) nodes round it.
inline void SlopeRuler(const char* what, const Field& f, const Box& box, int r) {
    std::vector<double> h(72, 0);
    double sx2 = 0; for (int d = -r; d <= r; ++d) sx2 += (double)d * d;
    sx2 *= 2 * r + 1;
    for (int64_t j = box.y0 / f.cell + r; j <= box.y1 / f.cell - r; ++j)
        for (int64_t i = box.x0 / f.cell + r; i <= box.x1 / f.cell - r; ++i) {
            if (f.at(i, j) <= 0) continue;
            double gx = 0, gy = 0;
            for (int dy = -r; dy <= r; ++dy)
                for (int dx = -r; dx <= r; ++dx) { const double z = f.at(i + dx, j + dy) * 0.001; gx += dx * z; gy += dy * z; }
            gx /= sx2 * f.cell; gy /= sx2 * f.cell;
            if (gx * gx + gy * gy < 0.176327 * 0.176327) continue;
            const double deg = std::atan2(-gy, -gx) * 180 / 3.14159265358979323846 + 360;
            h[(int)std::floor(deg / 5 + 0.5) % 72] += 1;
        }
    char name[96]; snprintf(name, sizeof name, "%s slope %d m %dx%d", what, f.cell, 2 * r + 1, 2 * r + 1);
    Peaks(name, h, 360);
}

struct Flow { std::vector<int32_t> rcv; std::vector<int64_t> area; }; // of the finished 25 m ground

// As the layer's last flood: no steps.
inline Flow FinalFlow(const Result& r, uint64_t seed, int jitter) {
    const Field &h = r.fields.at("rivers25.height"), &rn = r.fields.at("rock400.rain");
    std::vector<int32_t> ground = h.v, sed(h.v.size(), 0), rain(h.v.size());
    for (size_t n = 0; n < rain.size(); ++n) rain[n] = rn.sample((int64_t)(n % h.w) * 25, (int64_t)(n / h.w) * 25);
    RiverGrid g; g.W = h.w; g.D = h.h; g.cell = 25; g.seed = seed; g.rain = rain.data(); g.h = ground.data(); g.sed = sed.data(); g.jitter = jitter;
    SolveRivers(g);
    return { g.rcv, g.area };
}

// Ridge lines: the divides between the pieces that the drainage falls into when it is cut at every confluence of two streams
// of 0.2 km2 and more. The direction of a divide at a point is the long axis of the divide points within `r` nodes.
inline void RidgeRuler(const char* what, const Field& h, const Flow& fl, const Box& box) {
    const int W = h.w, D = h.h;
    const size_t N = fl.rcv.size();
    const int64_t big = 200000; // m2
    std::vector<uint8_t> donors(N, 0);
    for (size_t k = 0; k < N; ++k) if (fl.rcv[k] >= 0 && fl.area[k] >= big && donors[fl.rcv[k]] < 9) ++donors[fl.rcv[k]];
    std::vector<int32_t> label(N, -1), path;
    for (size_t k = 0; k < N; ++k) {
        int32_t a = (int32_t)k; path.clear();
        while (label[a] < 0 && fl.rcv[a] >= 0 && !(fl.area[a] >= big && donors[fl.rcv[a]] >= 2)) { path.push_back(a); a = fl.rcv[a]; }
        const int32_t e = label[a] >= 0 ? label[a] : a;
        label[a] = e; for (int32_t q : path) label[q] = e;
    }
    const int PW = 2 * W, PD = 2 * D; // divide points on a half-node grid
    std::vector<uint8_t> at((size_t)PW * PD, 0);
    std::vector<std::pair<int, int>> pts;
    for (int y = 0; y + 1 < D; ++y)
        for (int x = 0; x + 1 < W; ++x) {
            const size_t a = (size_t)y * W + x;
            for (int side = 0; side < 2; ++side) {
                const size_t b = side ? a + W : a + 1;
                const int64_t wx = (int64_t)x * h.cell, wy = (int64_t)y * h.cell;
                if (wx < box.x0 || wx > box.x1 || wy < box.y0 || wy > box.y1 || h.v[a] <= 0 || h.v[b] <= 0) continue;
                if (label[a] == label[b] || fl.area[a] >= big / 4 || fl.area[b] >= big / 4) continue;
                const int px = 2 * x + !side, py = 2 * y + side;
                at[(size_t)py * PW + px] = 1; pts.push_back({ px, py });
            }
        }
    for (int r : { 4, 12 }) { // nodes: windows of 200 and 600 m
        std::vector<double> hist(36, 0);
        const int R = 2 * r;
        for (const auto& [px, py] : pts) {
            double n = 0, sx = 0, sy = 0, xx = 0, yy = 0, xy = 0;
            for (int dy = -R; dy <= R; ++dy)
                for (int dx = -R; dx <= R; ++dx) {
                    const int x = px + dx, y = py + dy;
                    if (x < 0 || y < 0 || x >= PW || y >= PD || dx * dx + dy * dy > R * R || !at[(size_t)y * PW + x]) continue;
                    ++n; sx += dx; sy += dy; xx += (double)dx * dx; yy += (double)dy * dy; xy += (double)dx * dy;
                }
            if (n < r) continue;
            const double cx = xx / n - sx / n * sx / n, cy = yy / n - sy / n * sy / n, c = xy / n - sx / n * sy / n;
            const double half = (cx + cy) / 2, dif = std::sqrt((cx - cy) * (cx - cy) / 4 + c * c);
            if (half - dif > 0.15 * (half + dif)) continue; // no line here (a junction or a blob)
            const double deg = 0.5 * std::atan2(2 * c, cx - cy) * 180 / 3.14159265358979323846 + 180;
            hist[(int)std::floor(deg / 5 + 0.5) % 36] += 1;
        }
        char name[96]; snprintf(name, sizeof name, "%s ridge %d m window", what, 2 * r * h.cell);
        Peaks(name, hist, 180);
    }
}

// Ground with 60 m or more between its lowest and highest point within 1 km (the 200 m layer's ground).
inline bool HillyAt(const Field& h, int64_t x, int64_t y) {
    int32_t lo = INT32_MAX, hi = INT32_MIN;
    for (int dy = -1000; dy <= 1000; dy += 500)
        for (int dx = -1000; dx <= 1000; dx += 500) { const int32_t v = h.sample(x + dx, y + dy); lo = std::min(lo, v); hi = std::max(hi, v); }
    return hi - lo > 60000;
}

// Board 11353's ruler on the 25 m river cells (2 km2 and more): the longest stretch within 25 m of a straight line at any
// angle, and the share of hilly river length in stretches over 1 km.
inline void RiverRuler(const char* what, const Result& r, const Flow& fl, const Box& box) {
    const Field &h = r.fields.at("rivers25.height"), &area = r.fields.at("rivers25.area"), &mid = r.fields.at("rivers200.height");
    const size_t N = h.v.size();
    std::vector<uint8_t> river(N, 0), hilly(N, 0), inLong(N, 0);
    for (size_t n = 0; n < N; ++n) {
        const int64_t x = (int64_t)(n % h.w) * 25, y = (int64_t)(n / h.w) * 25;
        river[n] = fl.rcv[n] >= 0 && area.v[n] >= 2000 && h.v[n] > 0 && x >= box.x0 && x <= box.x1 && y >= box.y0 && y <= box.y1;
        if (river[n]) hilly[n] = HillyAt(mid, x, y);
    }
    double longest = 0, len = 0, lenLong = 0;
    for (const Stretch& s : StraightRuns(h.w, 25, fl.rcv, river)) {
        longest = std::max(longest, s.length);
        if (s.length > 1000) for (const size_t q : s.cells) inLong[q] = 1;
    }
    for (size_t n = 0; n < N; ++n) {
        if (!river[n] || !hilly[n]) continue;
        const size_t o = fl.rcv[n];
        const double l = 25 * std::hypot((double)(o % h.w) - (double)(n % h.w), (double)(o / h.w) - (double)(n / h.w));
        len += l; if (inLong[n]) lenLong += l;
    }
    printf("ruler %s rivers: hilly %.0f km, longest straight %.0f m, in stretches over 1 km %.1f%% of hilly length\n", what, len / 1000, longest, 100.0 * lenLong / std::max(1.0, len));
}

inline void Rulers(const char* what, const Result& r, const Config& c, int jitter) {
    const Flow fl = FinalFlow(r, c.seed, jitter);
    for (const char* name : { "rivers25.height", "slopes10.height" })
        for (int rad : { 1, 4 }) SlopeRuler(what, r.fields.at(name), c.area, rad);
    RidgeRuler(what, r.fields.at("rivers25.height"), fl, c.area);
    RiverRuler(what, r, fl, c.area);
}

// What the ridge ruler reads where the ground has no preferred direction: turned noise at three sizes, 24 km at 25 m, drained
// by the layers' own flood and routing. Peaks here belong to the ruler and the 8-direction routing, not to the stack.
inline void RidgeNull(uint64_t seed) {
    Field h; h.cell = 25; h.w = h.h = 961; h.unit = "mm"; h.v.resize((size_t)h.w * h.h);
    ParallelCells(h.v.size(), 6, [&](size_t n) {
        const int64_t x = (int64_t)(n % h.w) * 25, y = (int64_t)(n / h.w) * 25;
        h.v[n] = 500000 + (int32_t)(((int64_t)TurnedNoise(x, y, 3000, seed + 1, 1) * 250000 + (int64_t)TurnedNoise(x, y, 1100, seed + 2, 4) * 90000 + (int64_t)TurnedNoise(x, y, 400, seed + 3, 6) * 20000) / 32768);
    });
    for (int jitter : { 0, 400 }) {
        std::vector<int32_t> ground = h.v, sed(h.v.size(), 0), rain(h.v.size(), 1000);
        RiverGrid g; g.W = h.w; g.D = h.h; g.cell = 25; g.seed = seed; g.rain = rain.data(); g.h = ground.data(); g.sed = sed.data(); g.jitter = jitter;
        SolveRivers(g);
        RidgeRuler(jitter ? "null jitter400" : "null plain", h, { g.rcv, g.area }, { 2000, 2000, 22000, 22000 });
    }
}

} // namespace stack

#endif // STACK_RULERS_H
