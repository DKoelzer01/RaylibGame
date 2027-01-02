#ifndef STACK_ROCK3D_LOOK_H
#define STACK_ROCK3D_LOOK_H

// (#2516, plan A3) OFFLINE PROTOTYPE: what the stored bricks of rock3d_bricks.h come to. Measures of the pass lines and CPU ray
// pictures, read from the ground plus the bricks alone, never from the wear's own cells. Nothing here is stored, so floats are fine.
//
// An overhang: columns 4-connected under one rock roof, with any open air between floor (or water) and roof (two neighbours need 0.25 m
// of it in common). Lip: its columns beside the open sky. Its depth, as the page words it: the roof's reach, the straight way from the
// innermost column to the nearest lip column, counted only where that lip column has `clear` m of open air. Its length: metres of river
// line beside its part of 2 m depth or more. `cut`: the measure set 1 was first reported with; it drops every column with less than
// `clear` m, so it loses the inner end of a wedge.
#include <cmath>
#include <functional>
#include <set>
#include "frame.h"
#include "rock3d_bricks.h"

namespace stack::rock3d {

struct Roof { int side = 0; double from = 0, to = 0; int length = 0; double depth = 0, least = 0, middle = 0, most = 0, over = 0, there = 0; uint8_t rock = 0; int64_t X = 0, Y = 0; size_t columns = 0; };

class Look {
public:
    const Ground& gr; const River& rv; Set s; Rect all;
    std::map<std::array<int32_t, 3>, const Brick3*> at; std::vector<uint8_t> has; // columns of 4 m with a brick beside
    int64_t zl = 0, zh = 0; int nx, ny; std::vector<int32_t> high, near, wet; // wet: the water that is drawn, if not the file's (OneWater); near: the river line's metre, -1 beyond 45 m
    Look(const Ground& g, const River& r, const Set& set, const Rect& a, const Built& b) : gr(g), rv(r), s(set), all(a), nx((int)(a.x1 - a.x0)), ny((int)(a.y1 - a.y0)) {
        high.resize((size_t)nx * ny); near.assign(high.size(), -1); has.assign(high.size() / 64, 0);
        for (const Brick3& q : b.bricks) {
            at[{ q.x, q.y, q.z }] = &q;
            const int bx = (int)(q.x - all.x0 / 8), by = (int)(q.y - all.y0 / 8);
            for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) if (bx + u >= 0 && by + v >= 0 && bx + u < nx / 8 && by + v < ny / 8) has[(size_t)(by + v) * (nx / 8) + bx + u] = 1;
        }
        int64_t least = INT64_MAX, most = INT64_MIN;
        for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
            const size_t c = (size_t)y * nx + x; high[c] = gr.height(all.x0 + x, all.y0 + y); least = std::min<int64_t>(least, high[c]);
            double best = 45.0 * 45.0;
            if (s.river) { int64_t least2 = 45000ll * 45000; for (int k = 0; k < (int)rv.line.size(); ++k) { const int64_t dx = rv.line[k].p.x - (all.x0 + x) * CELL, dy = rv.line[k].p.y - (all.y0 + y) * CELL; if (dx * dx + dy * dy < least2) { least2 = dx * dx + dy * dy; near[c] = k; } } } // ties as the rule decides them
            else for (int k = 0; k < (int)rv.line.size(); ++k) { const double dx = (rv.line[k].p.x - (all.x0 + x) * CELL) / 1000.0, dy = (rv.line[k].p.y - (all.y0 + y) * CELL) / 1000.0; if (dx * dx + dy * dy < best) { best = dx * dx + dy * dy; near[c] = k; } }
            if (near[c] >= 0) most = std::max<int64_t>(most, rv.line[near[c]].level + 25000);
        }
        for (const Brick3& q : b.bricks) most = std::max<int64_t>(most, (q.z + 2) * 8ll * CELL);
        zl = FloorDiv(least, CELL) - 8; zh = FloorDiv(most, CELL) + 2;
    }
    size_t col(int64_t X, int64_t Y) const { return (size_t)(std::clamp<int64_t>(Y - all.y0, 0, ny - 1) * nx + std::clamp<int64_t>(X - all.x0, 0, nx - 1)); }
    int dist(int64_t X, int64_t Y, int64_t Z) const { // of 1/16 m
        const size_t c = col(X, Y);
        if (has[(size_t)(c / nx / 8) * (nx / 8) + c % nx / 8]) if (auto it = at.find({ (int32_t)FloorDiv(X, 8), (int32_t)FloorDiv(Y, 8), (int32_t)FloorDiv(Z, 8) }); it != at.end()) return it->second->dist[(size_t)((Z & 7) << 6 | (Y & 7) << 3 | (X & 7))];
        return Quant(std::clamp<int64_t>(high[c] - Z * CELL, -CELL, CELL));
    }
    int32_t level(int64_t X, int64_t Y) const { return wet.empty() || X < all.x0 || Y < all.y0 || X >= all.x1 || Y >= all.y1 ? gr.level(X * CELL, Y * CELL) : wet[col(X, Y)]; } // the water over a column, mm
    bool rock(int64_t X, int64_t Y, int64_t Z) const { return dist(X, Y, Z) > 0; }
    uint8_t code(int64_t X, int64_t Y, int64_t Z, bool* block = nullptr) const {
        if (auto it = at.find({ (int32_t)FloorDiv(X, 8), (int32_t)FloorDiv(Y, 8), (int32_t)FloorDiv(Z, 8) }); it != at.end()) if (const uint8_t v = it->second->rock[(size_t)((Z & 7) << 6 | (Y & 7) << 3 | (X & 7))]) { if (block) *block = true; return v; }
        return gr.code(gr.column(X, Y), Z * CELL);
    }
    bool right(int64_t X, int64_t Y, int k) const { const Place& t = rv.line[k]; return t.ux * (Y * CELL - t.p.y) - t.uy * (X * CELL - t.p.x) < 0; }

    int64_t floating(std::vector<std::vector<std::array<int64_t, 3>>>* which = nullptr) const { // a flood fill of its own over the stored samples: pieces not joined to the ground, by faces; which: each piece's samples
        const int64_t nz = zh - zl; std::vector<uint8_t> v((size_t)(nz * nx * ny));
        for (int64_t z = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) v[(size_t)((z * ny + y) * nx + x)] = rock(all.x0 + x, all.y0 + y, zl + z);
        std::vector<int64_t> q;
        std::vector<std::array<int64_t, 3>>* piece = nullptr;
        auto flood = [&](int64_t c) {
            q.push_back(c); v[(size_t)c] = 0;
            while (!q.empty()) {
                const int64_t a = q.back(), x = a % nx, y = a / nx % ny, z = a / nx / ny; q.pop_back();
                if (piece) piece->push_back({ all.x0 + x, all.y0 + y, zl + z });
                auto go = [&](bool in, int64_t b) { if (in && v[(size_t)b]) { v[(size_t)b] = 0; q.push_back(b); } };
                go(x > 0, a - 1); go(x + 1 < nx, a + 1); go(y > 0, a - nx); go(y + 1 < ny, a + nx); go(z > 0, a - (int64_t)nx * ny); go(z + 1 < nz, a + (int64_t)nx * ny);
            }
        };
        flood(0); int64_t pieces = 0;
        for (int64_t c = 0; c < (int64_t)v.size(); ++c) if (v[(size_t)c]) { ++pieces; if (which) { which->emplace_back(); piece = &which->back(); } flood(c); }
        return pieces;
    }

    std::vector<Roof> overhangs(double clear, bool cut = false, int from = -1, int to = -1) const { // places from..to of the line: the site's own unless given
        if (from < 0) { from = rv.first; to = rv.last; }
        struct Gap { int x, y; double lo, hi; int64_t top; bool lip = false; int part = -1; };
        std::vector<Gap> gaps; std::vector<std::vector<int>> of((size_t)nx * ny);
        auto edge = [&](int64_t X, int64_t Y, int64_t Z) { const int a = dist(X, Y, Z), b = dist(X, Y, Z + 1); return (Z + (double)a / (a - b)) * 0.5; }; // where the surface runs between two samples, m
        for (int y = 1; y + 1 < ny; ++y) for (int x = 1; x + 1 < nx; ++x) {
            const int k = near[(size_t)y * nx + x];
            if (k < from || k > to || k < 0 || !has[(size_t)(y / 8) * (nx / 8) + x / 8]) continue;
            const int64_t X = all.x0 + x, Y = all.y0 + y; double floor = 0; bool air = false;
            for (int64_t z = zl; z < zh; ++z) {
                const bool r = rock(X, Y, z);
                if (!r && !air) { air = true; floor = edge(X, Y, z - 1); }
                else if (r && air) {
                    air = false; const double hi = edge(X, Y, z - 1), lo = std::max(floor, rv.line[k].level / 1000.0);
                    if (cut ? hi - lo >= clear : hi > lo) { of[(size_t)y * nx + x].push_back((int)gaps.size()); gaps.push_back({ x, y, lo, hi, z - 1 }); }
                }
            }
        }
        static constexpr int dx[4] = { 1, -1, 0, 0 }, dy[4] = { 0, 0, 1, -1 };
        auto beside = [&](const Gap& a, int d, auto&& f) { for (int b : of[(size_t)(a.y + dy[d]) * nx + a.x + dx[d]]) if (std::min(a.hi, gaps[b].hi) - std::max(a.lo, gaps[b].lo) > 0.25) f(b); };
        for (size_t k = 0; k < gaps.size(); ++k) for (int d = 0; d < 4; ++d) {
            Gap& a = gaps[k]; const int64_t X = all.x0 + a.x + dx[d], Y = all.y0 + a.y + dy[d]; bool sky = true;
            for (int64_t z = a.top; z < zh && sky; ++z) sky = !rock(X, Y, z);
            if (sky) a.lip = true;
        }
        // the straight way to the nearest open place, not the way along the grid
        std::vector<Roof> out; int parts = 0;
        for (size_t k = 0; k < gaps.size(); ++k) if (gaps[k].part < 0) {
            std::vector<int> p{ (int)k }; gaps[k].part = parts;
            for (size_t i = 0; i < p.size(); ++i) { const Gap a = gaps[p[i]]; for (int d = 0; d < 4; ++d) beside(a, d, [&](int b) { if (gaps[b].part < 0) { gaps[b].part = parts; p.push_back(b); } }); }
            ++parts;
            Roof r; std::vector<double> lip; std::set<int> deep; std::map<int, int> sides, rocks; r.columns = p.size(); r.from = 1e9; r.to = -1e9;
            for (int a : p) if (gaps[a].lip) lip.push_back(gaps[a].hi - gaps[a].lo);
            if (lip.empty()) continue; // a closed hollow
            for (int a : p) {
                Gap& c = gaps[a]; const int m = near[(size_t)c.y * nx + c.x]; double d = 1e9, open = 0;
                for (int b : p) if (gaps[b].lip) { const double e = std::hypot(gaps[b].x - c.x, gaps[b].y - c.y) * 0.5 + 0.5, u = gaps[b].hi - gaps[b].lo; if (e < d || (e == d && u > open)) { d = e; open = u; } }
                if (open < clear) d = 0; // the way in is too low
                if (d > r.depth) { r.there = open; r.depth = d; r.X = all.x0 + c.x; r.Y = all.y0 + c.y; r.over = c.hi - rv.line[m].level / 1000.0; }
                if (d >= 2) deep.insert(m);
                r.from = std::min<double>(r.from, m - rv.first); r.to = std::max<double>(r.to, m - rv.first);
                ++sides[right(all.x0 + c.x, all.y0 + c.y, m)]; ++rocks[code(all.x0 + c.x, all.y0 + c.y, c.top + 1)];
            }
            if (r.depth <= 0) continue; // no lip column is high enough
            std::sort(lip.begin(), lip.end()); r.least = lip.front(); r.middle = lip[lip.size() / 2]; r.most = lip.back(); r.length = (int)deep.size();
            r.side = sides[1] > sides[0]; for (const auto& [c, m] : rocks) if (!r.rock || m > rocks[r.rock]) r.rock = c;
            out.push_back(r);
        }
        std::sort(out.begin(), out.end(), [](const Roof& a, const Roof& b) { return a.columns > b.columns; });
        return out;
    }

    double top(int64_t X, int64_t Y) const { // the highest rock of a column, m
        const size_t c = col(X, Y);
        if (!has[(size_t)(c / nx / 8) * (nx / 8) + c % nx / 8]) return high[c] / 1000.0;
        int64_t z = std::max<int64_t>(zh, FloorDiv(high[c], CELL) + 1); while (z > zl && !rock(X, Y, z)) --z;
        const int a = dist(X, Y, z), b = dist(X, Y, z + 1);
        return (z + (double)a / (a - b)) * 0.5;
    }
    // Metres of river line whose bank on that side has a face steeper than 60 degrees and at least 2 m high (over water); [1]: right
    // `edges`, per bank: metres whose steep face stands in shale alone, from the water to 1 m over its top edge; and those of them whose top
    // edge lies within 0.5 m of the flood's level (the flood drew the edge, not the rock)
    std::array<int, 2> steep(double* steepest = nullptr, double* tallest = nullptr, std::array<std::array<int, 2>, 2>* edges = nullptr) const {
        std::array<int, 2> out{};
        std::vector<double> tops(high.size()); for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) tops[(size_t)y * nx + x] = near[(size_t)y * nx + x] >= 0 ? top(all.x0 + x, all.y0 + y) : high[(size_t)y * nx + x] / 1000.0;
        auto H = [&](double x, double y) { const int64_t i = (int64_t)std::floor(x * 2), j = (int64_t)std::floor(y * 2); const double u = x * 2 - i, v = y * 2 - j; return (tops[col(i, j)] * (1 - u) + tops[col(i + 1, j)] * u) * (1 - v) + (tops[col(i, j + 1)] * (1 - u) + tops[col(i + 1, j + 1)] * u) * v; };
        for (int k = rv.first; k <= rv.last; ++k) for (int side = 0; side < 2; ++side) {
            const Place& t = rv.line[k]; const double wx = (side ? t.uy : -t.uy) / 1024.0, wy = (side ? -t.ux : t.ux) / 1024.0, w = t.level / 1000.0; bool any = false, shale = false, drawn = false;
            for (double q = 0; q < 40; q += 0.1) {
                const double x = t.p.x / 1000.0 + wx * q, y = t.p.y / 1000.0 + wy * q, a = std::max(w, H(x, y)), rise = H(x + wx * 1.1547, y + wy * 1.1547) - a;
                if (steepest) *steepest = std::max(*steepest, std::atan(rise / 1.1547) * 57.29578);
                if (rise >= 2) { any = true; if (tallest) *tallest = std::max(*tallest, H(x + wx * 1.5, y + wy * 1.5) - a); }
                if (rise < 2 || !edges || drawn) continue;
                auto at2 = [&](double e) { return H(t.p.x / 1000.0 + wx * e, t.p.y / 1000.0 + wy * e); };
                double e = q; for (double u = q; u < q + 1.1547; u += 0.05) if (at2(u + 0.1) - at2(u) > at2(e + 0.1) - at2(e)) e = u; // the steepest part of it
                while (e < q + 20 && at2(e + 0.5) - at2(e) >= 0.866) e += 0.02;
                while (e < q + 20 && at2(e + 0.02) - at2(e) >= 0.02 * 1.732) e += 0.02;
                const double edge = at2(e); bool soft = true;
                for (int64_t Z = FloorDiv(t.level, CELL) + 1; Z * 0.5 <= edge + 1 && soft; ++Z) soft = codeAt(k, side, e + 0.25, Z) == SHALE;
                if (soft) { shale = true; drawn = std::abs(edge - t.flood(s) / 1000.0) <= 0.5; }
            }
            if (edges) { (*edges)[(size_t)side][0] += shale; (*edges)[(size_t)side][1] += drawn; }
            out[(size_t)side] += any;
        }
        return out;
    }
    // How far shale faces between water and flood went back, m, on one bank of one place: the mean over the heights that start in shale.
    // `whole`: written after the first run. Where a low hump before the bank is gone altogether, the plain measure runs on to the bank
    // behind it (up to 18 m at the bend); `whole` stops where the first rock ended at the start, so it gives what really went.
    double back(int k, bool rightBank, bool whole = false) const {
        const Place& t = rv.line[k]; const double wx = (rightBank ? t.uy : -t.uy) / 1024.0, wy = (rightBank ? -t.ux : t.ux) / 1024.0; double sum = 0; int n = 0;
        for (int64_t Z = FloorDiv(t.level, CELL) + 1; Z * CELL <= t.flood(s); ++Z) {
            double a = -1, b = -1;
            for (double q = 0; q < 40 && b < 0; q += 0.1) {
                const int64_t X = (int64_t)std::lround((t.p.x / 1000.0 + wx * q) * 2), Y = (int64_t)std::lround((t.p.y / 1000.0 + wy * q) * 2);
                if (a < 0 && high[col(X, Y)] > Z * CELL) { if (gr.code(gr.column(X, Y), Z * CELL) != SHALE) break; a = q; }
                if (a >= 0 && (rock(X, Y, Z) || (whole && high[col(X, Y)] <= Z * CELL))) b = q;
            }
            if (a >= 0) { sum += (b < 0 ? 40 : b) - a; ++n; }
        }
        return n ? sum / n : -1;
    }
    // The first rock at one height on the way out from the river's middle, m; -1: none within 40 m
    double face(int k, bool rightBank, int64_t Z, bool now) const {
        const Place& t = rv.line[k]; const double wx = (rightBank ? t.uy : -t.uy) / 1024.0, wy = (rightBank ? -t.ux : t.ux) / 1024.0;
        for (double q = 0; q < 40; q += 0.1) { const int64_t X = (int64_t)std::lround((t.p.x / 1000.0 + wx * q) * 2), Y = (int64_t)std::lround((t.p.y / 1000.0 + wy * q) * 2); if (now ? rock(X, Y, Z) : high[col(X, Y)] > Z * CELL) return q; }
        return -1;
    }
    uint8_t codeAt(int k, bool rightBank, double q, int64_t Z) const { const Place& t = rv.line[k]; const double s = rightBank ? q : -q; return gr.code(gr.column(std::lround((t.p.x / 1000.0 + t.uy / 1024.0 * s) * 2), std::lround((t.p.y / 1000.0 - t.ux / 1024.0 * s) * 2)), Z * CELL); }
    // Where harder rock lies on shale in the bank between water and flood, metres: how far the shale's top went back, how far the
    // rock over it, how far that stands out now, and how far over a floor 1 m lower. False: no such contact.
    bool ledge(int k, bool rightBank, std::array<double, 4>& o) const {
        const Place& t = rv.line[k];
        for (int64_t Z = FloorDiv(t.level, CELL) + 1; Z * CELL <= t.flood(s); ++Z) {
            const double a = face(k, rightBank, Z, false), h = face(k, rightBank, Z + 1, false);
            if (a < 0 || h < 0 || codeAt(k, rightBank, a + 0.5, Z) != SHALE || codeAt(k, rightBank, h + 0.5, Z + 1) == SHALE) continue;
            const double b = face(k, rightBank, Z, true), g = face(k, rightBank, Z + 1, true), c = face(k, rightBank, Z - 1, true);
            if (b < 0 || g < 0 || c < 0 || b - a > 6 || g - h > 6) return false; // or a hump that is gone: the next rock is another
            o = { b - a, g - h, b - g, c - g };
            return true;
        }
        return false;
    }
};

// ---- pictures ----
struct Pic {
    int w, h; std::vector<uint8_t> rgb;
    Pic(int W, int H) : w(W), h(H), rgb((size_t)W * H * 3, 0) {}
    void put(int x, int y, int r, int g, int b) { if (x >= 0 && y >= 0 && x < w && y < h) { uint8_t* p = &rgb[((size_t)y * w + x) * 3]; p[0] = (uint8_t)std::clamp(r, 0, 255); p[1] = (uint8_t)std::clamp(g, 0, 255); p[2] = (uint8_t)std::clamp(b, 0, 255); } }
    void text(int x, int y, const std::string& t, int size = 2, int r = 255, int g = 255, int b = 255) {
        static constexpr uint8_t f[59][5] = { {0,0,0,0,0},{0,0,95,0,0},{0,7,0,7,0},{20,127,20,127,20},{36,42,127,42,18},{35,19,8,100,98},{54,73,86,32,80},{0,8,7,3,0},{0,28,34,65,0},{0,65,34,28,0},{42,28,127,28,42},{8,8,62,8,8},{0,128,112,48,0},{8,8,8,8,8},{0,0,96,96,0},{32,16,8,4,2},
            {62,81,73,69,62},{0,66,127,64,0},{114,73,73,73,70},{33,65,73,77,51},{24,20,18,127,16},{39,69,69,69,57},{60,74,73,73,49},{65,33,17,9,7},{54,73,73,73,54},{70,73,73,41,30},{0,0,20,0,0},{0,64,52,0,0},{0,8,20,34,65},{20,20,20,20,20},{0,65,34,20,8},{2,1,89,9,6},{62,65,93,89,78},
            {124,18,17,18,124},{127,73,73,73,54},{62,65,65,65,34},{127,65,65,65,62},{127,73,73,73,65},{127,9,9,9,1},{62,65,65,81,115},{127,8,8,8,127},{0,65,127,65,0},{32,64,65,63,1},{127,8,20,34,65},{127,64,64,64,64},{127,2,28,2,127},{127,4,8,16,127},{62,65,65,65,62},{127,9,9,9,6},{62,65,81,33,94},{127,9,25,41,70},{38,73,73,73,50},{3,1,127,1,3},{63,64,64,64,63},{31,32,64,32,31},{63,64,56,64,63},{99,20,8,20,99},{3,4,120,4,3},{97,89,73,77,67} };
        for (char c : t) { const int u = c >= 'a' && c <= 'z' ? c - 32 : c, k = u >= 32 && u <= 90 ? u - 32 : 31; for (int i = 0; i < 5; ++i) for (int j = 0; j < 8; ++j) if (f[k][i] >> j & 1) for (int q = 0; q < size * size; ++q) put(x + i * size + q % size, y + j * size + q / size, r, g, b); x += 6 * size; }
    }
    void caption(const std::vector<std::string>& lines) { // a dark strip at the foot
        const int tall = (int)lines.size() * 20 + 8;
        rgb.resize((size_t)w * (h + tall) * 3, 24); h += tall; for (size_t k = 0; k < lines.size(); ++k) text(8, h - tall + 6 + (int)k * 20, lines[k]);
    }
};
using V3 = std::array<double, 3>;
inline V3 operator+(const V3& a, const V3& b) { return { a[0] + b[0], a[1] + b[1], a[2] + b[2] }; }
inline V3 operator-(const V3& a, const V3& b) { return { a[0] - b[0], a[1] - b[1], a[2] - b[2] }; }
inline V3 operator*(const V3& a, double t) { return { a[0] * t, a[1] * t, a[2] * t }; }
inline double Dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline V3 Unit(const V3& a) { return a * (1 / std::sqrt(std::max(1e-12, Dot(a, a)))); }
inline V3 Cross(const V3& a, const V3& b) { return { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] }; }

constexpr int kColour[9][3] = { { 0, 0, 0 }, { 178, 150, 144 }, { 70, 70, 76 }, { 206, 164, 108 }, { 196, 194, 176 }, { 222, 220, 222 }, { 104, 108, 120 }, { 184, 134, 84 }, { 170, 168, 140 } };

struct Eye { V3 at, to; double fov = 62; };

class Rays {
public:
    const Look& l; V3 sun, pole; const std::vector<float>*loss = nullptr, *tops = nullptr; bool stripes = true; // the thin beds' paint; off where real steps are looked for
    Rays(const Look& look, const V3& light, const V3& poleAt) : l(look), sun(Unit(light)), pole(poleAt) {}
    double lost(const V3& p) const { const size_t c = l.col(std::lround(p[0] * 2), std::lround(p[1] * 2)); return p[2] < (*tops)[c] - 0.6 ? 1 : (*loss)[c]; } // the loss averaged over 2 m (MeanLoss); under a roof never soil
    double ground(double x, double y) const { const double a = x * 2, b = y * 2; const int64_t i = (int64_t)std::floor(a), j = (int64_t)std::floor(b); const double u = a - i, v = b - j; return ((l.high[l.col(i, j)] * (1 - u) + l.high[l.col(i + 1, j)] * u) * (1 - v) + (l.high[l.col(i, j + 1)] * (1 - u) + l.high[l.col(i + 1, j + 1)] * u) * v) / 1000; }
    bool bricks(double x, double y) const { const size_t c = l.col((int64_t)std::lround(x * 2), (int64_t)std::lround(y * 2)); return l.has[(size_t)(c / l.nx / 8) * (l.nx / 8) + c % l.nx / 8]; }
    double rock(const V3& p) const { // m, > 0 inside, held in half a metre
        if (!bricks(p[0], p[1])) return std::clamp(ground(p[0], p[1]) - p[2], -.5, .5);
        const double a = p[0] * 2, b = p[1] * 2, c = p[2] * 2; const int64_t i = (int64_t)std::floor(a), j = (int64_t)std::floor(b), k = (int64_t)std::floor(c); double sum = 0;
        bool stored = false; for (int q = 0; q < 8 && !stored; ++q) stored = l.at.count({ (int32_t)FloorDiv(i + (q & 1), 8), (int32_t)FloorDiv(j + (q >> 1 & 1), 8), (int32_t)FloorDiv(k + (q >> 2), 8) }) > 0;
        if (!stored) return std::clamp(ground(p[0], p[1]) - p[2], -.5, .5); // no brick at any corner: the ground itself, as in the before picture
        for (int q = 0; q < 8; ++q) sum += l.dist(i + (q & 1), j + (q >> 1 & 1), k + (q >> 2)) * (q & 1 ? a - i : 1 - a + i) * (q & 2 ? b - j : 1 - b + j) * (q & 4 ? c - k : 1 - c + k);
        return sum / 16;
    }
    // the first rock along the ray, or -1
    double hit(const V3& o, const V3& d, double far) const {
        double t = 0.02, last = 0;
        while (t < far) {
            const V3 p = o + d * t; const double over = p[2] - ground(p[0], p[1]);
            if (over > 12) { if (d[2] > 0 && over > 90) return -1; last = t; t += std::max(0.12, (over - 6) * 0.4); continue; }
            if (rock(p) > 0) { double a = last, b = t; for (int k = 0; k < 8; ++k) { const double m = (a + b) / 2; (rock(o + d * m) > 0 ? b : a) = m; } return b; }
            last = t; t += bricks(p[0], p[1]) || over < 0.6 ? 0.12 : std::max(0.12, std::min(over * 0.4, 3.0));
        }
        return -1;
    }
    double water(const V3& o, const V3& d, double far) const { // where the ray meets the file's water, or -1
        if (d[2] >= -1e-4) return -1;
        for (double t = 0; t < far; t += 0.5) { const V3 p = o + d * t; const int32_t w = l.wet.empty() ? l.gr.level((int64_t)(p[0] * 1000), (int64_t)(p[1] * 1000)) : l.level(std::lround(p[0] * 2), std::lround(p[1] * 2)); if (w != bakedfile::kNoLevel && p[2] <= w / 1000.0 + 0.02) return std::max(0.0, t + (w / 1000.0 - p[2]) / d[2]); }
        return -1;
    }
    V3 normal(const V3& p) const { constexpr double e = 0.3; return Unit(V3{ rock({ p[0] - e, p[1], p[2] }) - rock({ p[0] + e, p[1], p[2] }), rock({ p[0], p[1] - e, p[2] }) - rock({ p[0], p[1] + e, p[2] }), rock({ p[0], p[1], p[2] - e }) - rock({ p[0], p[1], p[2] + e }) }); }
    V3 colour(const V3& o, const V3& d) const {
        V3 sky = V3{ 150, 178, 208 } * (1 - 0.35 * std::max(0.0, d[2]));
        const double far = 160, t = hit(o, d, far), w = water(o, d, t < 0 ? far : t);
        // a pole of 2 m, red and white by half metres
        const double A = d[0] * d[0] + d[1] * d[1], B = (o[0] - pole[0]) * d[0] + (o[1] - pole[1]) * d[1], C = (o[0] - pole[0]) * (o[0] - pole[0]) + (o[1] - pole[1]) * (o[1] - pole[1]) - 0.0049, D = B * B - A * C;
        if (D > 0 && pole[2] > 0) { const double k = (-B - std::sqrt(D)) / A, z = o[2] + d[2] * k - pole[2]; if (k > 0 && z >= 0 && z <= 2 && (t < 0 || k < t) && (w < 0 || k < w)) return (int)(z * 2) & 1 ? V3{ 245, 245, 245 } : V3{ 215, 30, 30 }; }
        V3 c = sky;
        if (t >= 0) {
            const V3 p = o + d * t, n = normal(p), in = p - n * 0.2; bool block = false;
            const int64_t X = (int64_t)std::lround(in[0] * 2), Y = (int64_t)std::lround(in[1] * 2), Z = (int64_t)std::lround(in[2] * 2);
            const uint8_t k = l.code(X, Y, Z, &block); const int* q = kColour[k];
            const double bed = !stripes ? 1 : 0.93 + 0.14 * (Hash32((uint64_t)FloorDiv((int64_t)(p[2] * 1000) - l.gr.column(X, Y).bed, 330)) >> 16) / 65536.0; // thin beds, paint only
            c = V3{ (double)q[0], (double)q[1], (double)q[2] } * bed;
            if (block) c = c * 0.9 + V3{ 26, 10, 0 };
            else if (n[2] > 0.72 && (loss ? lost(p) : std::abs(p[2] - ground(p[0], p[1]))) < 0.2) c = { 112, 128, 74 }; // soil where the old surface stands and is under 44 degrees: paint only
            double light = std::max(0.0, Dot(n, sun)); if (light > 0 && hit(p + n * 0.15, sun, 60) >= 0) light = 0;
            const V3 a = Unit(Cross(n, std::abs(n[2]) < 0.9 ? V3{ 0, 0, 1 } : V3{ 1, 0, 0 })), b = Cross(n, a); double open = 0;
            for (int r = 0; r < 8; ++r) { const double u = r * 0.7853982 + 0.3, h = r & 1 ? 0.45 : 0.8, m = std::sqrt(1 - h * h); if (hit(p + n * 0.15, n * h + a * (m * std::cos(u)) + b * (m * std::sin(u)), 5) < 0) open += 0.125; }
            c = c * (0.18 + 0.42 * open + 0.62 * light);
            c = c * std::exp(-t / 500) + sky * (1 - std::exp(-t / 500));
        }
        if (w >= 0 && (t < 0 || w < t)) { const double deep = t < 0 ? 1 : 1 - std::exp(-(t - w) * 0.9); c = c * (0.55 * (1 - deep)) + V3{ 46, 84, 96 } * (0.45 + 0.4 * deep) + sky * 0.12; }
        return c;
    }
    Pic shoot(const Eye& e, int w, int h, int threads) const {
        Pic p(w, h); const V3 f = Unit(e.to - e.at), r = Unit(Cross(f, { 0, 0, 1 })), u = Cross(r, f); const double k = std::tan(e.fov / 114.59156); std::atomic<int> next{ 0 };
        auto work = [&] { for (int y; (y = next++) < h;) for (int x = 0; x < w; ++x) {
            V3 c{}; for (int s = 0; s < 2; ++s) c = c + colour(e.at, Unit(f + r * (((x + .25 + .5 * s) * 2 / w - 1) * k) + u * ((1 - (y + .25 + .5 * s) * 2 / h) * k * h / w)));
            p.put(x, y, (int)(c[0] / 2), (int)(c[1] / 2), (int)(c[2] / 2)); } };
        std::vector<std::thread> pool; for (int q = 1; q < threads; ++q) pool.emplace_back(work);
        work(); for (std::thread& q : pool) q.join();
        return p;
    }
};

// The cut across the river at metre k: rock by its colour, what went hatched, blocks outlined, water and flood level.
inline Pic Section(const Look& l, int k, double side, double below, double above) {
    constexpr int PX = 20; const Place& t = l.rv.line[k]; const double wx = t.uy / 1024.0, wy = -t.ux / 1024.0, w = t.level / 1000.0, fl = t.flood(l.s) / 1000.0; // to the right
    Pic p((int)(2 * side * PX), (int)((below + above) * PX));
    for (int y = 0; y < p.h; ++y) for (int x = 0; x < p.w; ++x) {
        const double q = (x + .5) / PX - side, z = w + above - (y + .5) / PX; const int64_t X = (int64_t)std::lround((t.p.x / 1000.0 + wx * q) * 2), Y = (int64_t)std::lround((t.p.y / 1000.0 + wy * q) * 2), Z = (int64_t)std::lround(z * 2);
        const bool now = l.rock(X, Y, Z), then = Quant(std::clamp<int64_t>(l.high[l.col(X, Y)] - Z * CELL, -CELL, CELL)) > 0; bool block = false; const uint8_t c = now || then ? l.code(X, Y, Z, &block) : 0; const int32_t level = l.level(X, Y);
        V3 v{ 236, 240, 244 };
        if (now) { v = { (double)kColour[c][0], (double)kColour[c][1], (double)kColour[c][2] }; if (block) v = v * 0.7 + V3{ 70, 20, 0 }; }
        else if (level != bakedfile::kNoLevel && z * 1000 <= level) v = { 120, 170, 210 };
        else if (then) v = (x + y) / 4 % 3 ? V3{ 250, 214, 208 } : V3{ 226, 120, 110 };
        const double m = std::fmod(z - w + 100, 1.0), n = std::fmod(q + 100, 5.0);
        if (m < 0.05 || n < 0.05) v = v * 0.86;
        if (std::abs(z - fl) < 0.05 && x / 8 % 2) v = { 200, 30, 30 };
        if (std::abs(z - w) < 0.05) v = { 30, 80, 200 };
        p.put(x, y, (int)v[0], (int)v[1], (int)v[2]);
    }
    return p;
}

} // namespace stack::rock3d

#endif // STACK_ROCK3D_LOOK_H
