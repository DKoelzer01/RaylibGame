#ifndef STACK_PLATES_REPORT_H
#define STACK_PLATES_REPORT_H

// (#2516 new stack, board 11579) The marks of layer 1 from plates, measured the same way on rock400, and the sheet the user
// judges: relief beside a rock map with plate borders, faults and volcanoes. stacksim --report.
#include <cmath>
#include <map>
#include "layers_plates.h"
#include "rulers.h"

namespace stack {

// Land, height, rock shares, and what a player who starts anywhere on land finds within 10 km.
inline void PlanetReport(const char* what, const Result& r, const Box& box) {
    const Ground g(r);
    const Field& h = *g.h;
    const int64_t step = 200; const int W = (int)((box.x1 - box.x0) / step) + 1, D = (int)((box.y1 - box.y0) / step) + 1;
    std::vector<int8_t> rock((size_t)W * D, -1);
    std::vector<int32_t> land;
    size_t n[kRockCount] = {};
    for (int j = 0; j < D; ++j)
        for (int i = 0; i < W; ++i) {
            const int64_t x = box.x0 + i * step, y = box.y0 + j * step;
            const int32_t z = h.sample(x, y);
            if (z <= 0) continue;
            land.push_back(z); ++n[rock[(size_t)j * W + i] = (int8_t)g.rock(x, y)];
        }
    if (land.empty()) return;
    std::sort(land.begin(), land.end());
    printf("report %s: land %.1f%%, median %.0f m, p95 %.0f m, highest %.0f m; rock %% of land:", what, 100.0 * land.size() / rock.size(),
           land[land.size() / 2] / 1000.0, land[land.size() * 95 / 100] / 1000.0, land.back() / 1000.0);
    for (int t = 0; t < kRockCount; ++t) printf(" %s %.1f", kRockName[t], 100.0 * n[t] / land.size());
    // starts every 4 km on land: rock types that make up 2% or more of the land in the 20 km square round it
    int starts = 0, few[2] = {};
    for (int j = 50; j + 50 < D; j += 20)
        for (int i = 50; i + 50 < W; i += 20) {
            if (rock[(size_t)j * W + i] < 0) continue;
            int m[kRockCount] = {}, all = 0, types = 0;
            for (int b = -50; b <= 50; b += 2) for (int a = -50; a <= 50; a += 2) { const int t = rock[(size_t)(j + b) * W + i + a]; if (t >= 0) { ++m[t]; ++all; } }
            for (const int c : m) types += c * 50 >= all && c > 0;
            ++starts; few[0] += types < 3; few[1] += types < 4;
        }
    printf("; starts %d, under 3 rocks %.1f%%, under 4 %.1f%%\n", starts, 100.0 * few[0] / std::max(1, starts), 100.0 * few[1] / std::max(1, starts));
    if (!r.newest.count("plate")) return;
    const Field &plate = r.at("plate"), &kind = r.at("kind"), &border = r.at("border"), &fw = r.at("faultw");
    std::map<int32_t, size_t> size; size_t line[5] = {}, broken = 0;
    for (size_t c = 0; c < plate.v.size(); ++c) { ++size[plate.v[c]]; if (border.v[c] < 400) ++line[std::clamp(kind.v[c], 0, 4)]; broken += fw.v[c] > 300; }
    int plates = 0; std::string shares;
    for (const auto& [id, c] : size) if (c * 100 >= plate.v.size()) { ++plates; shares += " " + std::to_string(c * 100 / plate.v.size()); }
    const double km = 0.4 * 0.4 / 0.8; // nodes within 400 m of a line -> km of line
    printf("report %s: %d plates of 1%% or more of the planet (%%:%s); borders km: colliding %.0f, rift %.0f, sliding %.0f, old %.0f; %.1f%% of nodes within reach of a fault\n",
           what, plates, shares.c_str(), line[1] * km, line[2] * km, line[3] * km, line[4] * km, 100.0 * broken / plate.v.size());
}

// No shape of layer 1 may be cut off: the largest change between two places 20 m apart, along straight lines over the box
// (every other one east-west or north-south, the rest slanted). height mm, front (the basin's weight) in 1/1024. Where the
// height changes by 12 m or more, the 20 m are walked again 1 m at a time: a steep slope stays small there, a step does not.
struct Jumps { int64_t height = 0, front = 0, step = 0; }; // step: the largest change over 1 m
inline Jumps PlatesJumps(uint64_t seed, const int32_t* set, const Box& box, int lines) {
    plates::World world(seed, set);
    world.Hold(box.x0, box.y0, box.x1, box.y1);
    const int64_t wide = box.x1 - box.x0, high = box.y1 - box.y0;
    Jumps out;
    for (int k = 0; k < lines; ++k) {
        const int64_t a = (2 * k + 1) * wide / (2 * lines), b = box.y0 + (2 * k + 1) * high / (2 * lines);
        const int64_t x0 = k & 1 ? box.x0 : box.x0 + a, y0 = k & 1 ? b : box.y0;
        const int64_t dx = k & 1 ? 20 : (k & 2 ? (wide - 2 * a) * 20 / high : 0), dy = k & 1 ? (k & 2 ? (box.y0 + box.y1 - 2 * b) * 20 / wide : 0) : 20;
        const int64_t n = (k & 1 ? wide : high) / 20;
        plates::Spot last;
        for (int64_t i = 0; i <= n; ++i) {
            const plates::Spot q = world.At(x0 + i * dx, y0 + i * dy, true);
            if (i && std::abs(q.height - last.height) > out.height) out.height = std::abs(q.height - last.height);
            if (i) { out.front = std::max(out.front, std::abs(q.front - last.front)); }
            if (i && std::abs(q.height - last.height) >= 12000) { // walk these 20 m again, 1 m at a time
                int64_t h = last.height;
                for (int m = 1; m <= 20; ++m) {
                    const int64_t z = world.At(x0 + (i - 1) * dx + m * dx / 20, y0 + (i - 1) * dy + m * dy / 20, true).height;
                    if (std::abs(z - h) > 3800) { static int left = 3; if (left-- > 0) for (int e = -1; e <= 0; ++e) { const plates::Spot w = world.At(x0 + (i - 1) * dx + (m + e) * dx / 20, y0 + (i - 1) * dy + (m + e) * dy / 20, true);
                        printf("dbg h %lld fw %lld f %lld |", (long long)w.height, (long long)w.faultw, (long long)w.fault); for (int k = 0; k < 8; ++k) printf(" %lld", (long long)w.dbg[k]); printf("\n"); } }
                    out.step = std::max(out.step, std::abs(z - h)); h = z;
                }
            }
            last = q;
        }
    }
    return out;
}

// Do the rivers follow the faults (board 11622, 5)? Share of the river length (2 km2 and more, on land) within 300 m of a
// fault against the share of the land that is, on the river layer's own nodes. Faults weaker than `over` do not count.
inline void FaultRivers(const char* what, const Result& r, const Box& box, uint64_t seed, const int32_t* set) {
    const Field &h = r.at("height"), &area = r.at("area"), &down = r.fields.at(area.layer + ".down");
    plates::World world(seed, set);
    world.Hold(box.x0, box.y0, box.x1, box.y1);
    const int64_t cell = area.cell;
    for (const int over : { 0, 300 }) {
        auto near = [&](int64_t x, int64_t y) { const plates::Spot q = world.At(x, y, true); return q.faultw > over && std::abs(q.fault) <= 300; };
        size_t land = 0, landNear = 0; double len = 0, lenNear = 0;
        for (int64_t y = box.y0; y <= box.y1; y += cell)
            for (int64_t x = box.x0; x <= box.x1; x += cell) {
                if (h.sample(x, y) <= 0) continue;
                ++land; landNear += near(x, y);
                const int64_t i = x / cell, j = y / cell;
                const int32_t d = down.at(i, j);
                if (d < 0 || area.at(i, j) < 2000) continue;
                const int dx = d % 3 - 1, dy = d / 3 - 1;
                const double l = std::hypot((double)dx, (double)dy) * cell;
                len += l; if (near(x + dx * cell / 2, y + dy * cell / 2)) lenNear += l;
            }
        printf("report %s: faults of strength over %d permille: %.1f%% of river length (%.0f km) within 300 m of one, %.1f%% of land\n",
               what, over, 100.0 * lenNear / std::max(1.0, len), len / 1000, 100.0 * landNear / std::max<size_t>(1, land));
    }
}

// ------------------------------------------------------------------------------------------------------------ the sheet
struct Sheet {
    int W, H; std::vector<uint8_t> rgb;
    Sheet(int w, int h) : W(w), H(h), rgb((size_t)w * h * 3, 24) {}
    void dot(int x, int y, const uint8_t* c) { if (x >= 0 && y >= 0 && x < W && y < H) for (int k = 0; k < 3; ++k) rgb[((size_t)y * W + x) * 3 + k] = c[k]; }
    void block(int x, int y, int w, int h, const uint8_t* c) { for (int b = 0; b < h; ++b) for (int a = 0; a < w; ++a) dot(x + a, y + b, c); }
    void cone(int x, int y, int s) { // a volcano's sign
        static const uint8_t in[3] = { 255, 60, 0 }, out[3] = { 0, 0, 0 };
        for (int b = -s; b <= s; ++b) for (int a = -s; a <= s; ++a) if (2 * std::abs(a) <= b + s) dot(x + a, y + b, 2 * std::abs(a) + 4 > b + s || b == s ? out : in);
    }
    int text(int x, int y, const std::string& s, int k = 2) { // capitals, digits and . , - : / ( ) %
        static const uint8_t L[26][5] = { { 126, 17, 17, 17, 126 }, { 127, 73, 73, 73, 54 }, { 62, 65, 65, 65, 34 }, { 127, 65, 65, 34, 28 }, { 127, 73, 73, 73, 65 }, { 127, 9, 9, 9, 1 },
            { 62, 65, 73, 73, 122 }, { 127, 8, 8, 8, 127 }, { 0, 65, 127, 65, 0 }, { 32, 64, 65, 63, 1 }, { 127, 8, 20, 34, 65 }, { 127, 64, 64, 64, 64 }, { 127, 2, 12, 2, 127 }, { 127, 4, 8, 16, 127 },
            { 62, 65, 65, 65, 62 }, { 127, 9, 9, 9, 6 }, { 62, 65, 81, 33, 94 }, { 127, 9, 25, 41, 70 }, { 70, 73, 73, 73, 49 }, { 1, 1, 127, 1, 1 }, { 63, 64, 64, 64, 63 }, { 31, 32, 64, 32, 31 },
            { 63, 64, 56, 64, 63 }, { 99, 20, 8, 20, 99 }, { 7, 8, 112, 8, 7 }, { 97, 81, 73, 69, 67 } };
        static const uint8_t N[10][5] = { { 62, 81, 73, 69, 62 }, { 0, 66, 127, 64, 0 }, { 66, 97, 81, 73, 70 }, { 33, 65, 69, 75, 49 }, { 24, 20, 18, 127, 16 }, { 39, 69, 69, 69, 57 }, { 60, 74, 73, 73, 48 },
            { 1, 113, 9, 5, 3 }, { 54, 73, 73, 73, 54 }, { 6, 73, 73, 41, 30 } };
        static const std::map<char, std::vector<uint8_t>> P = { { '.', { 0, 96, 96, 0, 0 } }, { ',', { 0, 80, 48, 0, 0 } }, { '-', { 8, 8, 8, 8, 8 } }, { ':', { 0, 54, 54, 0, 0 } }, { '/', { 32, 16, 8, 4, 2 } },
            { '(', { 0, 28, 34, 65, 0 } }, { ')', { 0, 65, 34, 28, 0 } }, { '%', { 35, 19, 8, 100, 98 } } };
        static const uint8_t white[3] = { 235, 235, 235 };
        for (char c : s) {
            if (c >= 'a' && c <= 'z') c = (char)(c - 32);
            const uint8_t* g = c >= 'A' && c <= 'Z' ? L[c - 'A'] : c >= '0' && c <= '9' ? N[c - '0'] : P.count(c) ? P.at(c).data() : nullptr;
            if (g) for (int a = 0; a < 5; ++a) for (int b = 0; b < 7; ++b) if (g[a] >> b & 1) block(x + a * k, y + b * k, k, k, white);
            x += 6 * k;
        }
        return x;
    }
};

// `set`: the plates layer's settings, so borders, faults and vents are drawn from the same functions, not from resampled fields.
inline void PlatesSheet(const std::string& title, const Result& r, const Box& box, uint64_t seed, const int32_t* set, const std::string& path, int threads, int px = 1200) {
    static const uint8_t colour[kRockCount][3] = { { 226, 104, 128 }, { 62, 62, 78 }, { 226, 180, 84 }, { 124, 176, 206 }, { 246, 244, 238 }, { 132, 154, 92 } };
    static const uint8_t lineColour[5][3] = { { 0, 0, 0 }, { 214, 0, 0 }, { 255, 140, 0 }, { 176, 0, 224 }, { 0, 240, 220 } }, black[3] = { 0, 0, 0 };
    const int GAP = 20, HEAD = 40, FOOT = 104;
    Sheet s(px * 2 + GAP, px + HEAD + FOOT);
    const Ground g(r);
    const Field &h = *g.h, &area = r.at("area"), &lake = r.at("lake");
    const double step = (double)(box.x1 - box.x0) / px;
    const int64_t d = std::max<int64_t>(h.cell, (int64_t)step);
    const double steep = step > 100 ? 2.0 : 1.0; // the planet's relief is drawn twice as steep
    const int32_t minArea = step > 100 ? 12000 : 2000;
    plates::World world(seed, set);
    world.Hold(box.x0, box.y0, box.x1, box.y1);
    ParallelCells((size_t)px * px, threads, [&](size_t n) {
        const int x = (int)(n % px), y = (int)(n / px);
        const int64_t wx = box.x0 + (int64_t)(x * step), wy = box.y1 - (int64_t)(y * step); // north up
        const int32_t z = h.sample(wx, wy);
        const double gx = steep * (h.sample(wx + d, wy) - h.sample(wx - d, wy)) / (2000.0 * d), gy = steep * (h.sample(wx, wy + d) - h.sample(wx, wy - d)) / (2000.0 * d);
        const double light = std::clamp((0.55 * gx - 0.55 * gy + 0.63) / std::sqrt(gx * gx + gy * gy + 1), 0.0, 1.0);
        double a[3], b[3];
        if (z <= 0) { const double k = std::max(0.45, 1.0 + z / 900000.0); a[0] = b[0] = 58 * k; a[1] = b[1] = 98 * k; a[2] = b[2] = 160 * k; }
        else {
            static const double ramp[6][4] = { { 0, 104, 142, 88 }, { 250, 158, 168, 108 }, { 550, 182, 152, 104 }, { 900, 146, 112, 88 }, { 1300, 190, 184, 180 }, { 1800, 250, 250, 250 } };
            const double m = z / 1000.0; int k = 0; while (k < 4 && m > ramp[k + 1][0]) ++k;
            const double f = std::clamp((m - ramp[k][0]) / (ramp[k + 1][0] - ramp[k][0]), 0.0, 1.0);
            // the column as the layers read it (their inputs come through the spline)
            const Rock t = RockAt({ g.col[0]->spline(wx, wy), g.col[1]->spline(wx, wy), g.col[2]->spline(wx, wy), g.col[3]->spline(wx, wy), g.col[4]->spline(wx, wy) }, z);
            for (int c = 0; c < 3; ++c) { a[c] = (ramp[k][c + 1] * (1 - f) + ramp[k + 1][c + 1] * f) * (0.35 + 0.95 * light); b[c] = colour[t][c] * (0.62 + 0.5 * light); }
            if (lake.sample(wx, wy) > 1000) { a[0] = 70; a[1] = 140; a[2] = 220; for (int c = 0; c < 3; ++c) b[c] = a[c]; }
            else if (area.at(FloorDiv(wx + area.cell / 2, area.cell), FloorDiv(wy + area.cell / 2, area.cell)) >= minArea) { a[0] = 44; a[1] = 96; a[2] = 190; for (int c = 0; c < 3; ++c) b[c] = (b[c] + a[c]) / 2; }
        }
        const plates::Spot q = world.At(wx, wy, true);
        const double pen = std::max(1.6 * step, 1.0);
        if (q.faultw > 200 && std::abs(q.fault) < pen * 0.7) for (int c = 0; c < 3; ++c) b[c] = 10;
        if (q.kind && q.border < pen * (q.kind == plates::kOld ? 1.0 : 1.5)) for (int c = 0; c < 3; ++c) b[c] = lineColour[q.kind][c];
        uint8_t ca[3], cb[3];
        for (int c = 0; c < 3; ++c) { ca[c] = (uint8_t)std::clamp(a[c], 0.0, 255.0); cb[c] = (uint8_t)std::clamp(b[c], 0.0, 255.0); }
        s.dot(x, y + HEAD, ca); s.dot(x + px + GAP, y + HEAD, cb);
    });
    for (const plates::Vent& v : world.Vents(box.x0, box.y0, box.x1, box.y1, false)) {
        const int x = (int)((v.x - box.x0) / step), y = (int)((box.y1 - v.y) / step);
        if (x >= 0 && y >= 0 && x < px && y < px) s.cone(px + GAP + x, HEAD + y, 7);
    }
    s.text(8, 12, title + " - relief");
    s.text(px + GAP + 8, 12, "rock at the surface");
    int x = 8; const int y0 = HEAD + px + 14, y1 = y0 + 34;
    x = s.text(x, y0, "height m:");
    static const uint8_t legend[6][3] = { { 104, 142, 88 }, { 158, 168, 108 }, { 182, 152, 104 }, { 146, 112, 88 }, { 190, 184, 180 }, { 250, 250, 250 } }; static const char* at[6] = { "0", "250", "550", "900", "1300", "1800" };
    for (int k = 0; k < 6; ++k) { s.block(x + 14, y0 - 4, 30, 22, legend[k]); x = s.text(x + 50, y0, at[k]); }
    const double bar = (box.x1 - box.x0) / 1000.0 >= 100 ? 50 : 5; // km
    static const uint8_t white[3] = { 235, 235, 235 };
    s.block(8, y1 + 6, (int)(bar * 1000 / step), 4, white); s.text(20 + (int)(bar * 1000 / step), y1, std::to_string((int)bar) + " km");
    x = px + GAP + 8;
    for (int t = 0; t < kRockCount; ++t) { s.block(x, y0 - 4, 30, 22, colour[t]); x = s.text(x + 36, y0, kRockName[t]) + 16; }
    x = px + GAP + 8;
    static const char* names[5] = { "", "colliding", "rift", "sliding", "old border" };
    for (int k = 1; k < 5; ++k) { s.block(x, y1 + 4, 30, 5, lineColour[k]); x = s.text(x + 36, y1, names[k]) + 16; }
    s.block(x, y1 + 6, 30, 2, white); s.block(x, y1 + 5, 30, 4, black); x = s.text(x + 36, y1, "fault (black)") + 16;
    s.cone(x + 8, y1 + 7, 8); s.text(x + 24, y1, "volcano");
    WritePng(path, s.W, s.H, s.rgb);
    printf("report: sheet %s\n", path.c_str());
}

} // namespace stack

#endif // STACK_PLATES_REPORT_H
