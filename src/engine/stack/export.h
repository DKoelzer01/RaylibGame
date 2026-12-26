#ifndef STACK_EXPORT_H
#define STACK_EXPORT_H

// (#2516) stacksim --export <file> [--fine <x m> <y m> <side m>]: build the stack and write what the game's preview world
// reads (bakedpreview_format.h). Reads fields by NAME only (height, area, lake, wear, the rock column, table/spring/cavez/
// caver, gaplo/gaphi), so a changed layer needs no change here. What is decided here and not by a layer is all in this file:
// water levels, the joined passage with its entrance, the clean-up of cavities, and the walk's places.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <queue>
#include "../bakedpreview_format.h"
#include "tool.h"

namespace stack {

struct ExportOptions {
    std::string path;
    int64_t worldKm = 24, innerSide = 4000;
    int64_t fineX = 11200, fineY = 6100, fineSide = 1600; // the fine box's middle (m) and side
    uint64_t seed = 42;
    int threads = 6;
};

struct OutGrid {
    bakedfile::Grid g{};
    std::vector<int32_t> h, water, bed;
    std::vector<uint8_t> seq;
    std::vector<int8_t> massive;
};

inline OutGrid SampleGrid(const Result& r, int64_t x0, int64_t y0, int cell, int64_t side) {
    OutGrid o;
    const int n = (int)(side / cell) + 1;
    o.g = { (int32_t)x0, (int32_t)y0, cell, n, n };
    const size_t N = (size_t)n * n;
    o.h.resize(N); o.water.assign(N, bakedfile::kNoLevel); o.bed.resize(N); o.seq.resize(N); o.massive.resize(N);
    const Field &h = r.at("height"), &area = r.at("area"), &lake = r.at("lake"), &wet = r.fields.at("rivers25.height");
    const Field* wear = r.newest.count("wear") ? &r.at("wear") : nullptr;
    const Field *bed = &r.at("bed"), *gr = &r.at("granite"), *ba = &r.at("basalt"), *ka = &r.at("karst"), *sq = &r.at("seq");
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = (size_t)j * n + i;
            const int64_t x = x0 + (int64_t)i * cell, y = y0 + (int64_t)j * cell;
            const int32_t z = h.sample(x, y);
            o.h[k] = z;
            const Column c{ bed->spline(x, y), gr->spline(x, y), ba->spline(x, y), ka->spline(x, y), sq->spline(x, y) };
            o.bed[k] = c.bed; o.seq[k] = (uint8_t)Sequences::Step(c.seq);
            const int m = Massive(c);
            o.massive[k] = (int8_t)(m < 0 ? -1 : m + 1); // the game's RockType is the stack's + 1
            if (z <= 0) continue; // the sea is the game's own
            const int32_t deep = lake.sample(x, y);
            if (deep > 500) { // a lake: one level over its flooded nodes
                const int32_t level = wet.sample(x, y) + deep;
                if (level > z) o.water[k] = level;
            }
            if (area.sample(x, y) >= 2000) { // a river from 2 km2: old still water half way up the bed the weathering cut
                const int32_t cut = wear ? std::max(0, -wear->sample(x, y)) : 800;
                if (cut > 300) o.water[k] = std::max(o.water[k], z + cut / 2);
            }
        }
    for (int pass = 0; pass < 3; ++pass) { // carry each level a few nodes out: the ground then makes the shore, not a node's edge
        const std::vector<int32_t> was = o.water;
        for (int j = 1; j + 1 < n; ++j)
            for (int i = 1; i + 1 < n; ++i) {
                const size_t k = (size_t)j * n + i;
                if (was[k] != bakedfile::kNoLevel) continue;
                int32_t level = bakedfile::kNoLevel;
                for (size_t m : { k - 1, k + 1, k - n, k + n })
                    if (was[m] != bakedfile::kNoLevel && (level == bakedfile::kNoLevel || was[m] < level)) level = was[m];
                if (level != bakedfile::kNoLevel && o.h[k] > level - 1500) o.water[k] = level;
            }
    }
    return o;
}

// Layer 7's cavities, cleaned: small patches go; a column standing alone among cavities (a pillar in front of an undercut)
// takes their cavity; a roof that no uncut ground carries (a floating piece) keeps its column whole.
inline std::vector<bakedfile::Gap> CleanGaps(const Field& lo, const Field& hi, const OutGrid& fine, std::string& log) {
    const int n = fine.g.w;
    const size_t N = (size_t)n * n;
    std::vector<int32_t> a(N, 0), b(N, 0);
    size_t raw = 0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const size_t k = (size_t)j * n + i;
            const int64_t I = fine.g.x0 / 2 + i, J = fine.g.y0 / 2 + j;
            const int32_t l = lo.at(I, J), u = std::min(hi.at(I, J), fine.h[k] - 500);
            if (lo.at(I, J) != 0 && u - l >= 1000) { a[k] = l; b[k] = u; ++raw; }
        }
    auto has = [&](size_t k) { return b[k] > a[k]; };
    auto each = [&](size_t k, auto&& fn) {
        const int i = (int)(k % n), j = (int)(k / n);
        for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u)
            if ((u || v) && i + u >= 0 && j + v >= 0 && i + u < n && j + v < n) fn((size_t)(j + v) * n + i + u);
    };
    size_t pillars = 0, small = 0, floating = 0;
    for (int pass = 0; pass < 2; ++pass) {
        std::vector<int32_t> a2 = a, b2 = b;
        for (size_t k = 0; k < N; ++k) {
            if (has(k)) continue;
            int c = 0; int64_t sl = 0, su = 0;
            each(k, [&](size_t o) { if (has(o)) { ++c; sl += a[o]; su += b[o]; } });
            if (c < 5) continue;
            const int32_t l = (int32_t)(sl / c), u = std::min((int32_t)(su / c), fine.h[k] - 500);
            if (u - l >= 1000) { a2[k] = l; b2[k] = u; ++pillars; }
        }
        a.swap(a2); b.swap(b2);
    }
    std::vector<int32_t> mark(N, 0), q;
    for (size_t k = 0; k < N; ++k) { // patches under 6 columns
        if (!has(k) || mark[k]) continue;
        q.assign(1, (int32_t)k); mark[k] = 1;
        for (size_t at = 0; at < q.size(); ++at) each(q[at], [&](size_t o) { if (has(o) && !mark[o]) { mark[o] = 1; q.push_back((int32_t)o); } });
        if (q.size() < 6) for (int32_t o : q) { a[o] = b[o] = 0; ++small; }
    }
    // a roof is carried where it meets, sideways, ground without a cavity or a carried roof at its height
    std::vector<uint8_t> held(N, 0);
    q.clear();
    for (size_t k = 0; k < N; ++k) if (!has(k)) { held[k] = 1; q.push_back((int32_t)k); }
    for (size_t at = 0; at < q.size(); ++at) {
        const size_t c = q[at];
        each(c, [&](size_t o) {
            if (held[o] || !has(o)) return;
            const int32_t roofLow = b[o], roofTop = fine.h[o];
            const int32_t top = fine.h[c], bottom = has(c) ? b[c] : INT32_MIN;
            if (top > roofLow && bottom < roofTop) { held[o] = 1; q.push_back((int32_t)o); }
        });
    }
    std::vector<bakedfile::Gap> out;
    size_t tall = 0;
    for (size_t k = 0; k < N; ++k) {
        if (!has(k)) continue;
        if (!held[k]) { ++floating; continue; }
        tall += b[k] - a[k] >= 2000;
        out.push_back({ (int32_t)(k % n), (int32_t)(k / n), a[k], b[k] });
    }
    char line[256];
    snprintf(line, sizeof line, "export: cavities %zu columns from layer 7; +%zu pillar columns opened, -%zu in small patches, -%zu under floating roofs; %zu kept, %zu at least 2 m high\n",
             raw, pillars, small, floating, out.size(), tall);
    log += line;
    return out;
}

// One walkable tube from a spring to an entrance on a steep face, led along layer 5's passage flags where it can be.
struct Passage { std::vector<bakedfile::Segment> segs; std::vector<bakedfile::Point> points; };
inline bakedfile::Point MakePoint(const char* name, double x, double y, double z, double lx, double ly, double lz) {
    bakedfile::Point p{};
    snprintf(p.name, sizeof p.name, "%s", name);
    p.x = (float)x; p.y = (float)y; p.z = (float)z; p.lx = (float)lx; p.ly = (float)ly; p.lz = (float)lz;
    return p;
}
inline Passage JoinPassage(const Result& r, const ExportOptions& o, std::string& log) {
    Passage out;
    const Field &h = r.at("height"), &spring = r.at("spring"), &cavez = r.at("cavez"), &caver = r.at("caver"), &area = r.at("area");
    const int64_t half = o.fineSide / 2 - 50, C = 25;
    const int64_t i0 = (o.fineX - half) / C, j0 = (o.fineY - half) / C;
    const int n = (int)(2 * half / C) + 1;
    const size_t N = (size_t)n * n;
    auto X = [&](size_t k) { return (i0 + (int64_t)(k % n)) * C; };
    auto Y = [&](size_t k) { return (j0 + (int64_t)(k / n)) * C; };
    std::vector<double> z(N); std::vector<uint8_t> flag(N), steep(N), isSpring(N);
    for (size_t k = 0; k < N; ++k) {
        z[k] = h.sample(X(k), Y(k)) / 1000.0;
        flag[k] = caver.at(X(k) / C, Y(k) / C) > 0;
        isSpring[k] = spring.at(X(k) / C, Y(k) / C) > 0;
        const double gx = (h.sample(X(k) + 10, Y(k)) - h.sample(X(k) - 10, Y(k))) / 20000.0, gy = (h.sample(X(k), Y(k) + 10) - h.sample(X(k), Y(k) - 10)) / 20000.0;
        steep[k] = std::hypot(gx, gy) > 0.7;
    }
    { // where layer 5 has springs, for choosing a walk
        std::string at; int count = 0;
        for (int64_t y = 2000; y <= o.worldKm * 1000 - 2000; y += C)
            for (int64_t x = 2000; x <= o.worldKm * 1000 - 2000; x += C)
                if (spring.at(x / C, y / C) > 0 && ++count <= 300) { char t[32]; snprintf(t, sizeof t, " %lld,%lld", (long long)x, (long long)y); at += t; }
        log += "export: " + std::to_string(count) + " springs:" + at + "\n";
    }
    std::vector<size_t> springs;
    for (size_t k = 0; k < N; ++k) if (isSpring[k] && z[k] > 1) springs.push_back(k);
    bool ruled = false;
    if (springs.empty()) { // no spring of layer 5 here: the lowest dry node beside a river stands for one (reported)
        size_t best = N; double low = 1e18;
        for (size_t k = 0; k < N; ++k) if (z[k] > 1 && area.sample(X(k), Y(k)) >= 500 && z[k] < low) { low = z[k]; best = k; }
        if (best < N) { springs.push_back(best); ruled = true; }
    }
    // the best pair: from each spring a least-cost tree (flagged nodes cheap), then the entrance on a face with the most flags
    double bestScore = -1e18; std::vector<size_t> bestPath;
    for (size_t s : springs) {
        std::vector<double> cost(N, 1e18); std::vector<size_t> from(N, N);
        std::priority_queue<std::pair<double, size_t>, std::vector<std::pair<double, size_t>>, std::greater<>> q;
        cost[s] = 0; q.push({ 0, s });
        while (!q.empty()) {
            const auto [c, k] = q.top(); q.pop();
            if (c > cost[k]) continue;
            const int i = (int)(k % n), j = (int)(k / n);
            for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) {
                if ((!u && !v) || i + u < 0 || j + v < 0 || i + u >= n || j + v >= n) continue;
                const size_t m = (size_t)(j + v) * n + i + u;
                const double step = (u && v ? 1.414 : 1.0) * (flag[m] ? 1.0 : 6.0) * (z[m] < z[s] + 4 ? 8.0 : 1.0);
                if (c + step < cost[m]) { cost[m] = c + step; from[m] = k; q.push({ c + step, m }); }
            }
        }
        for (size_t e = 0; e < N; ++e) {
            if (!steep[e] || cost[e] > 1e17 || z[e] < z[s] + 1) continue;
            std::vector<size_t> path;
            for (size_t k = e; k != N; k = from[k]) path.push_back(k); // entrance .. spring
            const double len = (path.size() - 1) * (double)C;
            if (len < 120 || len > 700 || (z[e] - z[s]) / len > 0.3) continue;
            const size_t in = path[1];
            if (z[in] < z[e] + 5) continue; // the tube must go INTO the face there
            size_t flagged = 0, thin = 0;
            for (size_t i = 1; i + 1 < path.size(); ++i) {
                flagged += flag[path[i]];
                const double fl = z[e] + (z[s] - z[e]) * i / (path.size() - 1);
                thin += z[path[i]] < fl + 6;
            }
            const double score = 2.0 * flagged / path.size() - 2.0 * thin / path.size() - std::abs(len - 250) / 1000;
            if (score > bestScore) { bestScore = score; bestPath = path; }
        }
    }
    if (bestPath.empty()) { log += "export: NO PASSAGE: no spring and steep face in the fine box can be joined\n"; return out; }
    // floor: an even grade from the entrance to the spring, kept under the ground, never steeper than 1 in 2
    struct V { double x, y, z, r; };
    std::vector<V> v;
    const size_t P = bestPath.size();
    size_t flagged = 0;
    for (size_t i = 0; i < P; ++i) {
        const size_t k = bestPath[i];
        double fl = z[bestPath[0]] + (z[bestPath[P - 1]] - z[bestPath[0]]) * i / (P - 1);
        if (i > 0 && i + 1 < P) fl = std::min(fl, z[k] - 5.5);
        flagged += flag[k];
        const double rad = flag[k] ? std::min(4.0, std::max(2.0, caver.at(X(k) / C, Y(k) / C) / 1000.0)) : 2.0;
        v.push_back({ (double)X(k), (double)Y(k), fl - 0.3, rad });
    }
    for (size_t i = 2; i < P; ++i) v[i - 1].z = std::clamp(v[i - 1].z, v[i - 2].z - 0.5 * C, v[i - 2].z + 0.5 * C);
    for (int pass = 0; pass < 2; ++pass) { // Chaikin: no 45 degree corners
        std::vector<V> w{ v.front() };
        for (size_t i = 0; i + 1 < v.size(); ++i)
            for (double t : { 0.25, 0.75 })
                w.push_back({ v[i].x + (v[i + 1].x - v[i].x) * t, v[i].y + (v[i + 1].y - v[i].y) * t, v[i].z + (v[i + 1].z - v[i].z) * t, v[i].r + (v[i + 1].r - v[i].r) * t });
        w.push_back(v.back());
        v.swap(w);
    }
    // 8 m out of the face and past the spring, level, so both ends are open
    auto beyond = [](const V& a, const V& b) { const double d = std::max(1.0, std::hypot(a.x - b.x, a.y - b.y)); return V{ a.x + (a.x - b.x) / d * 8, a.y + (a.y - b.y) / d * 8, a.z, a.r }; };
    v.insert(v.begin(), beyond(v[0], v[1]));
    v.push_back(beyond(v[v.size() - 1], v[v.size() - 2]));
    double length = 0, cover = 0; size_t open = 0;
    for (size_t i = 0; i + 1 < v.size(); ++i) {
        out.segs.push_back({ (float)v[i].x, (float)v[i].y, (float)v[i].z, (float)v[i + 1].x, (float)v[i + 1].y, (float)v[i + 1].z, (float)v[i].r });
        length += std::hypot(v[i + 1].x - v[i].x, v[i + 1].y - v[i].y);
        const double c = h.sample((int64_t)v[i].x, (int64_t)v[i].y) / 1000.0 - v[i].z;
        cover += c; open += c < 1.6 * v[i].r;
    }
    const V &e = v[1], &in = v[std::min(v.size() - 1, (size_t)8)], &s = v[v.size() - 2], &sIn = v[v.size() > 9 ? v.size() - 9 : 0], &mid = v[v.size() / 2], &midN = v[v.size() / 2 + 4 < v.size() ? v.size() / 2 + 4 : v.size() - 1];
    const double dx = e.x - in.x, dy = e.y - in.y, dl = std::max(1.0, std::hypot(dx, dy));
    out.points.push_back(MakePoint("entrance", e.x + dx / dl * 14, e.y + dy / dl * 14, std::max(e.z + 1.0, h.sample((int64_t)(e.x + dx / dl * 14), (int64_t)(e.y + dy / dl * 14)) / 1000.0 + 1.0), e.x, e.y, e.z + 2));
    out.points.push_back(MakePoint("mouth", e.x, e.y, e.z, in.x, in.y, in.z + 1.5));
    out.points.push_back(MakePoint("passage", mid.x, mid.y, mid.z, midN.x, midN.y, midN.z + 1.5));
    out.points.push_back(MakePoint("spring", s.x, s.y, s.z, sIn.x, sIn.y, sIn.z + 1.5));
    char line[320];
    snprintf(line, sizeof line, "export: passage %.0f m, %zu segments, radius 2-4 m; %zu of %zu route nodes flagged by layer 5, the rest joined by rule; entrance placed by rule on a steep face at %.0f %.0f (%.0f m); spring at %.0f %.0f (%.0f m, %s); mean rock cover %.0f m, %zu segments open to the sky\n",
             length, out.segs.size(), flagged, P, e.x, e.y, e.z, s.x, s.y, s.z, ruled ? "BY RULE: layer 5 has none here" : "layer 5's", cover / out.segs.size(), open);
    log += line;
    return out;
}

inline bool Export(const ExportOptions& o) {
    ExtraOn().ice = ExtraOn().under = ExtraOn().weather = true;
    ExtraOn().rock3d = false;
    const std::vector<Layer> list = ThinStack();
    const auto t0 = std::chrono::steady_clock::now();
    const int64_t world = o.worldKm * 1000;
    Config c;
    c.world = c.area = { 0, 0, world, world };
    c.seed = o.seed; c.threads = o.threads;
    const Result r = Run(list, c);
    if (!r.ok) { printf("export: %s\n", r.error.c_str()); return false; }
    // the fine box again, the small relief down to 2 m: the slopes and the weathering at 2 m, then layer 7
    std::vector<Layer> fineList = list;
    for (size_t k = 0; k < fineList.size();) if (fineList[k].name == "weather5") fineList.erase(fineList.begin() + k); else ++k;
    Layer s2 = SlopesLayer(); s2.name = "slopes2"; s2.cell = 2;
    for (Setting& s : s2.settings) if (std::string(s.name) == "rough_mm") s.value = 900; // 10 m already laid the coarse roughness
    Layer w2 = WeatherLayer(); w2.name = "weather2"; w2.cell = 2;
    fineList.push_back(s2); fineList.push_back(w2); fineList.push_back(Rock3dLayer());
    Config f = c;
    const int64_t half = o.fineSide / 2, fx0 = (o.fineX - half) / 10 * 10, fy0 = (o.fineY - half) / 10 * 10;
    f.area = { fx0, fy0, fx0 + o.fineSide, fy0 + o.fineSide };
    const Result rf = Run(fineList, f);
    if (!rf.ok) { printf("export: %s\n", rf.error.c_str()); return false; }

    std::string log;
    std::vector<OutGrid> grids;
    grids.push_back(SampleGrid(r, 0, 0, 25, world));
    grids.push_back(SampleGrid(r, (o.fineX - o.innerSide / 2) / 10 * 10, (o.fineY - o.innerSide / 2) / 10 * 10, 5, o.innerSide));
    grids.push_back(SampleGrid(rf, fx0, fy0, 2, o.fineSide));
    const OutGrid& fine = grids.back();
    const std::vector<bakedfile::Gap> gaps = CleanGaps(rf.at("gaplo"), rf.at("gaphi"), fine, log);
    Passage pass = JoinPassage(r, o, log);
    // the walk's other places: by the biggest river in the fine box, and in front of the tallest wide cavity
    const Field &area = r.at("area"), &h = r.at("height");
    auto ground = [&](double x, double y) { return h.sample((int64_t)x, (int64_t)y) / 1000.0; };
    {
        int64_t bx = o.fineX, by = o.fineY; int32_t most = 0;
        for (int64_t y = fy0 + 100; y <= fy0 + o.fineSide - 100; y += 25)
            for (int64_t x = fx0 + 100; x <= fx0 + o.fineSide - 100; x += 25)
                if (area.at(x / 25, y / 25) > most) { most = area.at(x / 25, y / 25); bx = x; by = y; }
        int64_t sx = bx, sy = by, tx = bx, ty = by;
        for (int d = 10; d <= 80; d += 5) // the nearest dry ground, and a look on along the river
            for (int a = 0; a < 16 && sx == bx && sy == by; ++a) {
                const int64_t x = bx + (int64_t)std::lround(d * std::cos(a * 0.3927)), y = by + (int64_t)std::lround(d * std::sin(a * 0.3927));
                if (h.sample(x, y) > h.sample(bx, by) + 1200) { sx = x; sy = y; tx = bx - (y - by) * 4; ty = by + (x - bx) * 4; }
            }
        pass.points.insert(pass.points.begin(), MakePoint("valley", sx, sy, ground(sx, sy), tx, ty, ground(tx, ty) + 10));
        char line[128]; snprintf(line, sizeof line, "export: largest river in the fine box %.0f km2 at %lld %lld\n", most / 1000.0, (long long)bx, (long long)by); log += line;
    }
    {
        const int n = fine.g.w;
        // the widest room to stand in: columns whose 3 x 3 neighbourhood shares a clear height
        std::vector<int32_t> lo((size_t)n * n, 0), hi((size_t)n * n, 0);
        for (const bakedfile::Gap& g : gaps) { lo[(size_t)g.j * n + g.i] = g.lo; hi[(size_t)g.j * n + g.i] = g.hi; }
        int bestI = -1, bestJ = -1; int64_t score = 0; int32_t floorZ = 0, roofZ = 0;
        double outX = 0, outY = 0; // toward the open air beside the chosen room
        std::vector<uint8_t> room((size_t)n * n, 0);
        for (int j = 2; j < n - 2; ++j)
            for (int i = 2; i < n - 2; ++i) {
                int32_t f = INT32_MIN, c = INT32_MAX;
                for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) {
                    const size_t k = (size_t)(j + v) * n + i + u;
                    if (hi[k] <= lo[k]) { c = INT32_MIN; continue; }
                    f = std::max(f, lo[k]); c = std::min(c, hi[k]);
                }
                if ((int64_t)c - f >= 2200) room[(size_t)j * n + i] = 1;
            }
        size_t rooms = 0;
        for (int j = 8; j < n - 8; ++j)
            for (int i = 8; i < n - 8; ++i) {
                if (!room[(size_t)j * n + i]) continue;
                ++rooms;
                int32_t f = INT32_MIN, c = INT32_MAX;
                for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) { const size_t k = (size_t)(j + v) * n + i + u; f = std::max(f, lo[k]); c = std::min(c, hi[k]); }
                // an overhang, not a pocket: open air beside it, at its floor's height or under
                int64_t rock = 0, open = 0; double ux = 0, uy = 0;
                for (int v = -6; v <= 6; ++v) for (int u = -6; u <= 6; ++u) {
                    const size_t k = (size_t)(j + v) * n + i + u;
                    rock += room[k];
                    if (hi[k] <= lo[k] && fine.h[k] < f + 500) { ++open; ux += u; uy += v; }
                }
                const int64_t s = rock * std::min<int64_t>(open, 30) + 1;
                if (s > score) { score = s; bestI = i; bestJ = j; floorZ = f; roofZ = c; outX = ux; outY = uy; }
            }
        char line[160]; snprintf(line, sizeof line, "export: %zu columns (2 m) with room to stand under rock on 6 x 6 m\n", rooms); log += line;
        if (bestI >= 0) {
            const double x = fine.g.x0 + bestI * 2.0, y = fine.g.y0 + bestJ * 2.0, z = floorZ / 1000.0, eye = std::min(1.7, (roofZ - floorZ) / 2000.0 + 0.3);
            double dx = outX, dy = outY, dl = std::hypot(dx, dy);
            if (dl < 1) { dx = ground(x - 12, y) - ground(x + 12, y); dy = ground(x, y - 12) - ground(x, y + 12); dl = std::max(0.01, std::hypot(dx, dy)); }
            dx /= dl; dy /= dl; // out of the face
            // looking out and along the face, the roof overhead; z is the eye less 1.7 m
            pass.points.push_back(MakePoint("under", x, y, z + eye - 1.7, x + dx * 8 + dy * 8, y + dy * 8 - dx * 8, z + eye + 0.5));
            const double ox = x + dx * 22, oy = y + dy * 22;
            pass.points.push_back(MakePoint("face", ox, oy, std::max(ground(ox, oy), z) + 2, x, y, z + 1));
        }
    }

    bakedfile::Header head;
    head.seed = o.seed; head.originX = (int32_t)o.fineX; head.originY = (int32_t)o.fineY;
    head.seqSteps = Sequences::STEPS; head.seqTall = Sequences::TALL;
    head.grids = (int32_t)grids.size(); head.gaps = (int32_t)gaps.size(); head.segments = (int32_t)pass.segs.size(); head.points = (int32_t)pass.points.size();
    FILE* out = fopen(o.path.c_str(), "wb");
    if (!out) { printf("export: cannot write %s\n", o.path.c_str()); return false; }
    auto put = [&](const void* p, size_t size) { if (size) fwrite(p, 1, size, out); };
    put(&head, sizeof head);
    for (int s = 0; s < Sequences::STEPS; ++s) {
        uint8_t row[Sequences::TALL];
        for (int y = 0; y < Sequences::TALL; ++y) row[y] = (uint8_t)(Beds().type[s][y] + 1);
        put(row, sizeof row);
    }
    for (const OutGrid& g : grids) {
        put(&g.g, sizeof g.g);
        put(g.h.data(), g.h.size() * 4); put(g.water.data(), g.water.size() * 4); put(g.bed.data(), g.bed.size() * 4);
        put(g.seq.data(), g.seq.size()); put(g.massive.data(), g.massive.size());
    }
    put(gaps.data(), gaps.size() * sizeof(bakedfile::Gap));
    put(pass.segs.data(), pass.segs.size() * sizeof(bakedfile::Segment));
    put(pass.points.data(), pass.points.size() * sizeof(bakedfile::Point));
    const long bytes = ftell(out);
    fclose(out);
    printf("%s", log.c_str());
    for (const bakedfile::Point& p : pass.points) printf("export: point %s %.0f %.0f %.1f\n", p.name, p.x, p.y, p.z);
    printf("export: %s, %.1f MB, seed %llu, world %lld km, inner %lld m at 5 m, fine %lld m at 2 m round %lld %lld, %.1f s\n", o.path.c_str(), bytes / 1048576.0,
           (unsigned long long)o.seed, (long long)o.worldKm, (long long)o.innerSide, (long long)o.fineSide, (long long)o.fineX, (long long)o.fineY,
           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return true;
}

} // namespace stack

#endif // STACK_EXPORT_H
