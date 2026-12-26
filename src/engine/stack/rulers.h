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
    const Field &h = r.fields.at("rivers25.height"), &rn = r.at("rain");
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

// Board 11353's ruler on the 25 m river cells (2 km2 and more), along the river layer's own "down" (what the pictures
// draw): the longest stretch within a straight strip at any angle, and the share of hilly river length in stretches over
// 1 km. Cells under a lake of 1 m or more are not river here (the flood routes them in grid lines nobody sees).
// A strip 50 m wide ends at the first sidestep of one 200 m cell, which hid a 4 km river along a row with one bump in
// it (board 11546). So also RULED: along each of the four grid directions, river within 2 cells of one straight line, gaps
// up to 250 m bridged, 80 % of the length covered; the longest such line and the share of hilly length on lines of 2 km.
inline void RiverRuler(const char* what, const Result& r, const Box& box) {
    const Field &h = r.fields.at("rivers25.height"), &area = r.fields.at("rivers25.area"), &down = r.fields.at("rivers25.down"), &mid = r.fields.at("rivers200.height"), &lake = r.fields.at("rivers25.lake");
    const size_t N = h.v.size();
    std::vector<int32_t> rcv(N, -1);
    for (size_t n = 0; n < N; ++n) if (down.v[n] >= 0) rcv[n] = (int32_t)((int64_t)n + (int64_t)(down.v[n] / 3 - 1) * h.w + down.v[n] % 3 - 1);
    std::vector<uint8_t> river(N, 0), hilly(N, 0);
    for (size_t n = 0; n < N; ++n) {
        const int64_t x = (int64_t)(n % h.w) * 25, y = (int64_t)(n / h.w) * 25;
        river[n] = rcv[n] >= 0 && area.v[n] >= 2000 && h.v[n] > 0 && lake.v[n] < 1000 && x >= box.x0 && x <= box.x1 && y >= box.y0 && y <= box.y1;
        if (river[n]) hilly[n] = HillyAt(mid, x, y);
    }
    {
        static const int D[4][4] = { { 1, 0, 0, 1 }, { 0, 1, 1, 0 }, { 1, 1, 1, -1 }, { 1, -1, 1, 1 } }; // along, across
        double longest = 0, len = 0, on = 0;
        size_t from = 0; int dir = 0; int64_t back = 0, fore = 0;
        for (size_t n = 0; n < N; ++n) {
            if (!river[n]) continue;
            const int x = (int)(n % h.w), y = (int)(n / h.w);
            bool ruled = false;
            for (int d = 0; d < 4; ++d) {
                const double step = d < 2 ? 25 : 25 * std::sqrt(2.0);
                int end[2] = { 0, 0 }, hits = 1;
                for (int side = 0; side < 2; ++side)
                    for (int t = 1, miss = 0; miss <= 10; ++t) {
                        const int s = side ? -t : t;
                        bool hit = false;
                        for (int o = -2; o <= 2 && !hit; ++o) {
                            const int u = x + s * D[d][0] + o * D[d][2], v = y + s * D[d][1] + o * D[d][3];
                            hit = u >= 0 && v >= 0 && u < h.w && v < h.h && river[(size_t)v * h.w + u];
                        }
                        if (hit) { ++hits; end[side] = t; miss = 0; }
                        else ++miss;
                    }
                const double l = (end[0] + end[1]) * step;
                if (hits < 0.8 * (end[0] + end[1] + 1)) continue;
                if (l > longest) { longest = l; from = n; dir = d; fore = end[0]; back = end[1]; }
                ruled = ruled || l >= 2000;
            }
            if (!hilly[n]) continue;
            const size_t o = rcv[n];
            const double l = 25 * std::hypot((double)(o % h.w) - x, (double)(o / h.w) - y);
            len += l; if (ruled) on += l;
        }
        const int64_t mx = (int64_t)(from % h.w) - box.x0 / 25, my = box.y1 / 25 - (int64_t)(from / h.w);
        printf("ruler %s rivers ruled: longest %.0f m (map px %lld,%lld to %lld,%lld), on lines of 2 km %.1f%% of hilly length\n", what, longest,
               (long long)(mx - back * D[dir][0]), (long long)(my + back * D[dir][1]), (long long)(mx + fore * D[dir][0]), (long long)(my - fore * D[dir][1]), 100.0 * on / std::max(1.0, len));
    }
    for (int strip : { 50 }) {
        std::vector<uint8_t> inLong(N, 0);
        double longest = 0, len = 0, lenLong = 0;
        size_t from = 0, to = 0;
        for (const Stretch& s : StraightRuns(h.w, 25, rcv, river, strip)) {
            if (s.length > longest) { longest = s.length; from = s.cells.front(); to = s.cells.back(); }
            if (s.length > 1000) for (const size_t q : s.cells) inLong[q] = 1;
        }
        for (size_t n = 0; n < N; ++n) {
            if (!river[n] || !hilly[n]) continue;
            const size_t o = rcv[n];
            const double l = 25 * std::hypot((double)(o % h.w) - (double)(n % h.w), (double)(o / h.w) - (double)(n / h.w));
            len += l; if (inLong[n]) lenLong += l;
        }
        // where, in pixels of the map picture (25 m each, north up)
        auto px = [&](size_t n) { return (long long)((int64_t)(n % h.w) - box.x0 / 25); };
        auto py = [&](size_t n) { return (long long)(box.y1 / 25 - (int64_t)(n / h.w)); };
        printf("ruler %s rivers strip %d m: hilly %.0f km, longest straight %.0f m (map px %lld,%lld to %lld,%lld), in stretches over 1 km %.1f%% of hilly length\n",
               what, strip, len / 1000, longest, px(from), py(from), px(to), py(to), 100.0 * lenLong / std::max(1.0, len));
    }
}

// Median slope and median local relief (highest minus lowest within 1 km) of the land of a height field (board 11546).
inline void ShapeRuler(const char* what, const Field& h, const Box& box) {
    std::vector<int32_t> slope, relief;
    const int64_t c = h.cell;
    for (int64_t y = box.y0; y <= box.y1; y += 100)
        for (int64_t x = box.x0; x <= box.x1; x += 100) {
            const int64_t i = x / c, j = y / c;
            if (h.at(i, j) <= 0) continue;
            const double gx = (h.at(i + 1, j) - h.at(i - 1, j)) / (2000.0 * c), gy = (h.at(i, j + 1) - h.at(i, j - 1)) / (2000.0 * c);
            slope.push_back((int32_t)(std::atan(std::sqrt(gx * gx + gy * gy)) * 18000 / 3.14159265358979323846));
            if (x % 400 || y % 400) continue;
            int32_t lo = INT32_MAX, hi = INT32_MIN;
            for (int dy = -500; dy <= 500; dy += 100)
                for (int dx = -500; dx <= 500; dx += 100) { const int32_t v = h.sample(x + dx, y + dy); lo = std::min(lo, v); hi = std::max(hi, v); }
            relief.push_back(hi - lo);
        }
    auto median = [](std::vector<int32_t>& v) { if (v.empty()) return 0.0; std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end()); return (double)v[v.size() / 2]; };
    printf("ruler %s shape %s %d m: median slope %.2f deg, median 1 km relief %.0f m\n", what, h.layer.c_str(), h.cell, median(slope) / 100, median(relief) / 1000);
}

// The steepest slope between neighbouring 200 m points of the finished ground: what the 200 m grid has to carry (board 11564).
inline void WallRuler(const char* what, const Field& h, const Box& box) {
    std::vector<int32_t> s; // permille
    for (int64_t y = box.y0; y + 200 <= box.y1; y += 200)
        for (int64_t x = box.x0; x + 200 <= box.x1; x += 200) {
            const int32_t a = h.sample(x, y);
            if (a <= 0) continue;
            s.push_back(std::abs(h.sample(x + 200, y) - a) / 200);
            s.push_back(std::abs(h.sample(x, y + 200) - a) / 200);
        }
    if (s.empty()) return;
    std::sort(s.begin(), s.end());
    auto deg = [](int32_t p) { return std::atan(p / 1000.0) * 180 / 3.14159265358979323846; };
    printf("ruler %s walls over 200 m: p99 %.1f deg, p99.9 %.1f deg, steepest %.1f deg\n", what, deg(s[s.size() * 99 / 100]), deg(s[s.size() * 999 / 1000]), deg(s.back()));
}

inline void Rulers(const char* what, const Result& r, const Config& c, int jitter) {
    const Flow fl = FinalFlow(r, c.seed, jitter);
    for (const char* name : { "rivers25.height", "slopes10.height" })
        for (int rad : { 1, 4 }) SlopeRuler(what, r.fields.at(name), c.area, rad);
    RidgeRuler(what, r.fields.at("rivers25.height"), fl, c.area);
    RiverRuler(what, r, c.area);
    ShapeRuler(what, r.fields.at("slopes10.height"), c.area);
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

// ---------------------------------------------------------------------------------- the rock (board 11499)
// The rock at the ground's surface at (x, y) m, from the finished stack's finest height.
struct Ground {
    const Field* h; const Field* col[kColumnFields];
    explicit Ground(const Result& r) : h(&r.at("height")) { for (int k = 0; k < kColumnFields; ++k) col[k] = &r.at(kColumnName[k]); }
    Column column(int64_t x, int64_t y) const { return { col[0]->sample(x, y), col[1]->sample(x, y), col[2]->sample(x, y), col[3]->sample(x, y), col[4]->sample(x, y), col[5]->sample(x, y), col[6]->sample(x, y) }; }
    Rock rock(int64_t x, int64_t y) const { return RockAt(column(x, y), h->sample(x, y)); }
};

// Rock map (type colour, shaded by the relief, rivers from 2 km2) of a box.
inline void RockPicture(const Result& r, const Box& box, const std::string& path, int px = 1200) {
    static const uint8_t colour[kRockCount][3] = { { 214, 96, 120 }, { 70, 70, 84 }, { 222, 176, 90 }, { 120, 170, 196 }, { 236, 232, 224 }, { 126, 148, 92 } };
    const Ground g(r);
    const Field& area = r.at("area");
    const double step = (double)(box.x1 - box.x0) / px;
    std::vector<uint8_t> rgb((size_t)px * px * 3);
    for (int y = 0; y < px; ++y)
        for (int x = 0; x < px; ++x) {
            const int64_t wx = box.x0 + (int64_t)(x * step), wy = box.y1 - (int64_t)(y * step); // north up
            const int64_t d = std::max<int64_t>(g.h->cell, (int64_t)step);
            const double gx = (g.h->sample(wx + d, wy) - g.h->sample(wx - d, wy)) / (2000.0 * d), gy = (g.h->sample(wx, wy + d) - g.h->sample(wx, wy - d)) / (2000.0 * d);
            const double light = std::clamp((0.55 * gx - 0.55 * gy + 0.63) / std::sqrt(gx * gx + gy * gy + 1), 0.0, 1.0), k = 0.45 + 0.75 * light;
            const Rock t = g.rock(wx, wy);
            double c[3] = { colour[t][0] * k, colour[t][1] * k, colour[t][2] * k };
            if (g.h->sample(wx, wy) <= 0) { c[0] = 40; c[1] = 70; c[2] = 130; }
            bool river = false;
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di)
                    river = river || area.at(FloorDiv(wx + di * (int64_t)step / 2, area.cell), FloorDiv(wy + dj * (int64_t)step / 2, area.cell)) >= 2000;
            if (river) { c[0] = 20; c[1] = 60; c[2] = 230; }
            for (int k2 = 0; k2 < 3; ++k2) rgb[((size_t)y * px + x) * 3 + k2] = (uint8_t)std::min(255.0, c[k2]);
        }
    WritePng(path, px, px, rgb);
}

// Per rock type of the surface: share of the land, median relief (highest minus lowest within 1 km), median valley width
// (at river nodes of 2 km2 and more: across the flow, to where the ground stands 20 m above the river, at most 1 km a side).
inline void RockRuler(const char* what, const Result& r, const Box& box) {
    WallRuler(what, r.at("height"), box);
    const Ground g(r);
    const Field &h = *g.h, &area = r.at("area"), &down = r.fields.at(area.layer + ".down"), &bedH = r.fields.at(area.layer + ".height");
    size_t n[kRockCount] = {}, land = 0;
    std::vector<int32_t> relief[kRockCount], width[kRockCount];
    for (int64_t y = box.y0; y <= box.y1; y += 200)
        for (int64_t x = box.x0; x <= box.x1; x += 200) {
            if (h.sample(x, y) <= 0) continue;
            const Rock t = g.rock(x, y); ++n[t]; ++land;
            int32_t lo = INT32_MAX, hi = INT32_MIN;
            for (int dy = -500; dy <= 500; dy += 100)
                for (int dx = -500; dx <= 500; dx += 100) { const int32_t v = h.sample(x + dx, y + dy); lo = std::min(lo, v); hi = std::max(hi, v); }
            relief[t].push_back(hi - lo);
        }
    const int c = area.cell;
    for (int64_t j = box.y0 / c; j <= box.y1 / c; ++j)
        for (int64_t i = box.x0 / c; i <= box.x1 / c; ++i) {
            const int32_t d = down.at(i, j);
            if (d < 0 || area.at(i, j) < 2000 || bedH.at(i, j) <= 0) continue;
            const int ax = -(d / 3 - 1), ay = d % 3 - 1; // across the flow
            const double len = c * std::hypot(ax, ay);
            int32_t w = 0;
            for (int side = -1; side <= 1; side += 2)
                for (int k = 1; k * len <= 1000; ++k) {
                    if (bedH.at(i + side * ax * k, j + side * ay * k) > bedH.at(i, j) + 20000) break;
                    w += (int32_t)len;
                }
            width[g.rock(i * c, j * c)].push_back(w);
        }
    auto median = [](std::vector<int32_t>& v) { if (v.empty()) return -1.0; std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end()); return (double)v[v.size() / 2]; };
    for (int t = 0; t < kRockCount; ++t)
        printf("ruler %s rock %-9s: %5.1f%% of land, median relief %4.0f m (n %zu), median valley width %5.0f m (n %zu)\n", what, kRockName[t],
               100.0 * n[t] / std::max<size_t>(1, land), median(relief[t]) / 1000.0, relief[t].size(), median(width[t]), width[t].size());
}

// The largest river in the box (5 km2 and more) that runs from hard rock (granite, basalt) onto shale or sandstone.
inline bool Crossing(const Result& r, const Box& box, int64_t& ox, int64_t& oy) {
    const Ground g(r);
    const Field &area = r.at("area"), &down = r.fields.at(area.layer + ".down");
    const int c = area.cell;
    int32_t best = 4999; bool found = false;
    for (int64_t j = (box.y0 + 2000) / c; j <= (box.y1 - 2000) / c; ++j)
        for (int64_t i = (box.x0 + 2000) / c; i <= (box.x1 - 2000) / c; ++i) {
            const int32_t d = down.at(i, j);
            if (d < 0 || area.at(i, j) <= best) continue;
            const Rock a = g.rock(i * c, j * c), b = g.rock((i + d % 3 - 1) * c, (j + d / 3 - 1) * c);
            if ((a == kGranite || a == kBasalt) && (b == kShale || b == kSandstone)) { best = area.at(i, j); ox = i * c; oy = j * c; found = true; }
        }
    return found;
}

} // namespace stack

#endif // STACK_RULERS_H
